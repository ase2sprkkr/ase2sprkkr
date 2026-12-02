"""Native momentum-density input contracts for COMPTON and POSANI."""
import io
import pickle
import pytest
from ..input_parameters import InputParameters
from ...common.warnings import DataValidityError, DataValidityErrors, DataValidityWarning

ERRORS = (DataValidityError, DataValidityErrors)


@pytest.fixture(params=["COMPTON", "POSANI"])
def p(request):
    p = InputParameters.create(request.param)
    p.CONTROL.POTFIL.set("Fe.pot")
    p.TASK.PNMAX.set(3.0)
    return p


def test_defaults_and_discovery(p, tmp_path):
    text = p.to_string()
    split = p.task_name == "COMPTON"
    assert text.count("\tSPLITSS\n") == (2 if split else 0)
    assert ("GRID={5,5}" if split else "GRID={5}") in text
    assert ("NE={30,50}" if split else "NE={30}") in text
    if not split:
        assert "\tRDTAU\n" in text
    assert "EMAX=" not in text and "ImE=0.01" in text
    filename = tmp_path / "compton.in"
    filename.write_text(text)
    q = InputParameters.from_file(filename)
    assert q.TASK.TASK() == p.task_name
    assert q.TASK.NPMAX() == 250
    assert pickle.loads(pickle.dumps(q)).to_string() == text
    assert q.task_definition.mpi is True


def test_default_zero_warning(p):
    p.TASK.PNMAX.clear()
    with pytest.warns(DataValidityWarning, match="one point"):
        p.validate("save")


def test_vectors_and_paths_roundtrip(p):
    p.TASK.PNVEC.set([0., 0., 1.])
    p.TASK.PPVEC1.set([1., 0., 0.])
    p.TAU.TAUDIR.set("Fe.tau.dir")
    p.TAU.TAUPATH.set("cache")
    p.TASK.MEMODE.set(2)
    p.CONTROL.NONMAG.set(True)
    q = p._definition.read_from_file(io.StringIO(p.to_string()))
    assert q.TASK.PNVEC().tolist() == [0., 0., 1.]
    assert q.TAU.TAUPATH() == "cache"
    assert q.CONTROL.NONMAG()


@pytest.mark.parametrize("mode", ["NREL", "SREL", "SP-SREL"])
def test_mode(p, mode):
    p.MODE.MODE.set(mode)
    with pytest.raises(ERRORS, match="FREL"):
        p.validate("save")


@pytest.mark.parametrize("section", ["ENERGY", "TASK"])
def test_splitss(p, section):
    p[section].SPLITSS.set(p.task_name == "POSANI")
    with pytest.raises(ERRORS, match="SPLITSS"):
        p.validate("save")


@pytest.mark.parametrize("values", [dict(PNVEC=[0.,0.,0.]), dict(PPVEC1=[1.,0.,0.]),
                                     dict(PNVEC=[0.,0.,1.], PPVEC1=[1.,0.,1.]),
                                     dict(PNVEC=[0.,0.,1.], PPVEC2=[0.,1.,0.])])
def test_invalid_vectors(p, values):
    for name, value in values.items():
        p.TASK[name].set(value)
    with pytest.raises(ERRORS):
        p.validate("save")


def test_transverse_pair(p):
    p.TASK.PPVEC1.set([1.,0.,0.])
    p.TASK.PPVEC2.set([0.,1.,0.])
    p.validate("save")


def test_shifted_grid(p):
    p.TASK.SHFT.set(True)
    with pytest.raises(ERRORS, match="odd"):
        p.validate("save")
    p.TASK.NPN.set(51)
    p.TASK.NPP.set(51)
    p.validate("save")
    p.TASK.SHFT_PP.set(True)
    with pytest.raises(ERRORS, match="at most one"):
        p.validate("save")


def test_emd2d(p):
    p.TASK.EMD2D.set(True)
    with pytest.raises(ERRORS, match="scaling twice"):
        p.validate("save")
    p.TASK.PNMAX.set(0.)
    p.validate("save")


@pytest.mark.parametrize("name,value", [("NPMAX",1), ("NPMAX",10001), ("MEMODE",3), ("NPN",0), ("USE_PEQUIV",3)])
def test_invalid_counts(p, name,value):
    with pytest.raises(ERRORS):
        p.TASK[name].set(value)


def test_energy_ne(p):
    with pytest.raises(ERRORS):
        p.ENERGY.NE.set([0,50] if p.task_name == "COMPTON" else [0])


def test_contour_and_bz(p):
    p.ENERGY.GRID.set([3,5] if p.task_name == "COMPTON" else [3])
    with pytest.raises(ERRORS, match="GRID=5"):
        p.validate("save")
    p.ENERGY.GRID.set([5,5] if p.task_name == "COMPTON" else [5])
    p.TAU.BZINT.set("CLUSTER")
    with pytest.raises(ERRORS, match="POINTS"):
        p.validate("save")


@pytest.mark.parametrize("p", ["POSANI"], indirect=True)
def test_rdtaudata_required(p):
    p.CONTROL.RDTAU.set(False)
    with pytest.raises(ERRORS, match="RDTAU"):
        p.validate("save")


@pytest.mark.parametrize("p", ["POSANI"], indirect=True)
def test_sqq_2d_unsupported(p):
    p.TASK.MD2D.set(True)
    p.TASK.SQQ_RESOLVED.set(True)
    with pytest.raises(ERRORS, match="not implemented"):
        p.validate("save")
