from types import SimpleNamespace

import pytest

from ase2sprkkr.sprkkr.atomic_types import AtomicType


@pytest.mark.parametrize("attribute,valid,invalid", [
    ("n_electrons", 26, 25), ("n_core", 18, 17),
    ("n_valence", 8, 7), ("n_semicore", 0, 1),
])
def test_electron_count_setters_are_atomic(attribute, valid, invalid):
    atom = AtomicType("Fe", n_electrons=26, n_core=18, n_valence=8, n_semicore=0)
    assert getattr(atom, attribute) == valid
    setattr(atom, attribute, valid)
    assert getattr(atom, attribute) == valid
    atom._potential = SimpleNamespace(z=26)
    with pytest.raises(ValueError):
        setattr(atom, attribute, invalid)
    assert (atom.n_electrons, atom.n_core, atom.n_valence, atom.n_semicore) == (26, 18, 8, 0)
    assert atom._potential.z == 26
