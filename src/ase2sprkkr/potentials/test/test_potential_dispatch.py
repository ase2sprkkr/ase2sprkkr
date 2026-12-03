"""Native grammar-alternative dispatch and strict potential subclasses."""

from io import BytesIO
from pathlib import Path

import pytest
from pyparsing import ParseBaseException

from ..potential_base import Potential
from ..potentials import PeriodicPotential
from ..cluster_potentials import EmbeddedPotential, ClusterPotential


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
def test_native_clupot_uses_embedded_grammar(source_type):
    contents = CLUPOT.read_text(encoding="utf-8")
    if source_type == "file":
        with pytest.raises(ParseBaseException):
            PeriodicPotential.from_file(CLUPOT)
        with pytest.raises(ParseBaseException):
            EmbeddedPotential.from_file(PERIODIC)
        assert isinstance(PeriodicPotential.from_file(PERIODIC), PeriodicPotential)
        assert isinstance(EmbeddedPotential.from_file(CLUPOT), EmbeddedPotential)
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


def test_malformed_embedded_file_not_accepted_as_periodic():
    content = CLUPOT.read_text(encoding="utf-8").replace(
        "NQCLU       \t7", "NQCLU       \tnot_an_integer", 1
    )
    assert content != CLUPOT.read_text(encoding="utf-8")
    with pytest.raises(ParseBaseException):
        Potential.from_string(content)
    with pytest.raises(ParseBaseException):
        PeriodicPotential.from_string(content)
