"""Native grammar-alternative dispatch and strict potential subclasses."""

from io import BytesIO
from pathlib import Path

import pytest
from pyparsing import ParseBaseException
from ase.build import bulk

from ..potential_base import Potential
from ..potentials import PeriodicPotential
from ..cluster_potentials import EmbeddedPotential, ClusterPotential
from ...sprkkr.sprkkr_atoms import SPRKKRAtoms


CLUPOT = Path(__file__).parent.parent / "examples" / "Fe3CoFe3.clu.pot"
PERIODIC = Path(__file__).parent.parent / "examples" / "FePt.new.pot"


class _ReadOnce:
    def __init__(self, data):
        self.data = data
        self.calls = 0

    def read(self):
        self.calls += 1
        assert self.calls == 1, "The stream was read a second time"
        return self.data


@pytest.mark.parametrize("source_type", ("file", "stream", "binary"))
def test_native_clupot_uses_embedded_grammar(source_type, tmp_path):
    contents = CLUPOT.read_text(encoding="utf-8")
    if source_type == "file":
        from io import StringIO
        stream = StringIO(contents)
        assert Potential.is_cluster_file(stream) and stream.tell() == 0
        assert not Potential.is_cluster_file(StringIO("TITLE 'NQCLU 2'\nGLOBAL SYSTEM PARAMETER\nNQ 2\n"))
        assert Potential.is_cluster_file(CLUPOT)
        assert not Potential.is_cluster_file(tmp_path / "missing.pot")
    source = CLUPOT if source_type == "file" else (
        _ReadOnce(contents) if source_type == "stream" else BytesIO(contents.encode("utf-8")))
    potential = Potential.from_file(source)
    if source_type == "stream":
        assert source.calls == 1
    assert isinstance(potential, EmbeddedPotential)
    assert isinstance(potential, ClusterPotential)
    assert isinstance(potential, Potential)
    assert potential.host is None and potential.atoms is None
    global_parameters = potential.GLOBAL_SYSTEM_PARAMETER
    assert (global_parameters.NQCLU(), global_parameters.NTCLU(), global_parameters.NMCLU()) == (7, 7, 0)
    assert len(potential.SITES.DATA()) == 7
    assert [row["TXT"] for row in potential.TYPES.DATA()] == ["Fe", "Fe", "Fe", "Co", "Fe", "Fe", "Fe"]
    assert potential.SCF_INFO.SCFSTATUS() == "START"
    assert potential.MAGNETISATION_DIRECTION.DATA()[0]["IQ"] == 3


@pytest.mark.parametrize("cls, correct, wrong", [
    (PeriodicPotential, PERIODIC, CLUPOT), (EmbeddedPotential, CLUPOT, PERIODIC),
])
def test_specific_potential_classes_reject_opposite_format(cls, correct, wrong):
    with pytest.raises(ParseBaseException):
        cls.from_file(wrong)
    assert isinstance(cls.from_file(correct), cls)


def test_malformed_embedded_file_not_accepted_as_periodic():
    content = CLUPOT.read_text(encoding="utf-8").replace(
        "NQCLU       \t7", "NQCLU       \tnot_an_integer", 1
    )
    assert content != CLUPOT.read_text(encoding="utf-8")
    with pytest.raises(ParseBaseException):
        Potential.from_string(content)
    with pytest.raises(ParseBaseException):
        PeriodicPotential.from_string(content)


def test_common_from_atoms_uses_concrete_subclasses():
    assert isinstance(Potential(), PeriodicPotential)
    host = Potential.from_atoms(bulk("Cu", "fcc", a=3.61))
    assert isinstance(host, PeriodicPotential)
    cluster_atoms = SPRKKRAtoms.from_embedding(host, [(0, (0, 0, 0), "Fe")])
    embedded = Potential.from_atoms(cluster_atoms)
    assert isinstance(embedded, EmbeddedPotential)
    assert embedded.host is host
    assert Potential.from_atoms(cluster_atoms) is embedded
    assert not embedded.is_scf_converged()
