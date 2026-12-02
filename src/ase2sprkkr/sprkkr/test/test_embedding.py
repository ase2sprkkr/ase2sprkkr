"""Public embedding API, Site identity, and ASE operation regression tests."""

import numpy as np
import pytest
from ase import Atoms

from ..embedding import EMBEDDING_ARRAY, EMBEDDING_HOST
from ..sprkkr_atoms import SPRKKRAtoms


def host(pbc=(True, True, True)):
    return Atoms("CuNi", positions=[[0, 0, 0], [1, 1, 1]],
                 cell=[2, 2, 4], pbc=pbc)


def test_embedding_displacement_and_change_of_reference():
    h = host()
    atoms = SPRKKRAtoms.from_embedding(h, [(0, (1, 0, 0), "Fe"),
                                           (1, (0, 1, 0), {"Ni": 1.0})])
    first = atoms.sites[0]
    assert first.index == 0
    assert first.embedding.original_site == 0
    assert first.embedding.cell_index == (1, 0, 0)
    np.testing.assert_allclose(first.embedding.reference_position, [2, 0, 0])
    np.testing.assert_allclose(first.embedding.displacement, [0, 0, 0])

    first.embedding.displacement = [0.01, 0.02, 0.03]
    np.testing.assert_allclose(atoms.positions[0], [2.01, 0.02, 0.03])
    atoms.positions[0, 2] += 0.07
    np.testing.assert_allclose(first.embedding.displacement, [0.01, 0.02, 0.10])

    first.embedding.cell_index = [2, -1, 0]
    assert first.embedding.cell_index == (2, -1, 0)
    np.testing.assert_allclose(first.embedding.displacement, [0.01, 0.02, 0.10])
    first.embedding.original_site = 1
    assert first.embedding.original_site == 1
    np.testing.assert_allclose(first.embedding.displacement, [0.01, 0.02, 0.10])
    assert atoms.arrays[EMBEDDING_ARRAY].dtype.kind in "iu"
    assert atoms.arrays[EMBEDDING_ARRAY].shape == (2, 6)
    atoms.info.pop(EMBEDDING_HOST)
    with pytest.raises(ValueError, match="sprkkr_embedding_host"):
        atoms.sites[0].embedding.cell_index = (1, 0, 0)
    with pytest.raises(ValueError, match="sprkkr_embedding_host"):
        atoms.sites[0].embedding.displacement = (0, 0, 0)
    atoms.info[EMBEDDING_HOST] = h
    with pytest.raises(TypeError):
        atoms.sites[0].embedding.cell_index = (0.5, 0, 0)
    with pytest.raises(IndexError):
        atoms.sites[0].embedding.original_site = 10


def test_input_parameters_use_embedding_host_from_ase_metadata():
    from ...input_parameters.input_parameters import InputParameters

    reference = host()
    embedded = SPRKKRAtoms.from_embedding(reference, [(0, (0, 0, 0), "Fe")])
    atoms = Atoms(
        embedded.get_chemical_symbols(), positions=embedded.positions,
        cell=embedded.cell, pbc=embedded.pbc, info=dict(embedded.info),
    )
    atoms.new_array(EMBEDDING_ARRAY, embedded.arrays[EMBEDDING_ARRAY].copy())

    parameters = InputParameters.create("SCF")
    io_data = parameters.set_from_atoms(atoms)

    assert parameters.cluster_type == "embedded"
    assert io_data.atoms is reference


def test_2d_embedding_cell_indices_and_native_translations():
    h = host(pbc=(True, True, False))
    atoms = SPRKKRAtoms.from_embedding(h, [(0, (1, 2), "Fe")])
    site = atoms.sites[0]
    assert site.embedding.cell_index == (1, 2)
    site.embedding.cell_index = (1, 2, 0, 0, 0)
    assert site.embedding.translation_vector == (1, 2, 0, 0, 0)
    with pytest.raises(ValueError, match="Expected 2 or 5"):
        site.embedding.cell_index = (1, 2, 3)
    with pytest.raises(ValueError):
        site.embedding.cell_index = [1]


def test_repeat_creates_distinct_sites_and_preserves_displacement():
    h = host()
    atoms = SPRKKRAtoms.from_embedding(h, [(0, (0, 0, 0), "Fe"),
                                           (1, (0, 0, 0), "Ni")])
    atoms.sites[0].embedding.displacement = (0.08, 0, 0)
    original_type = atoms.sites[0].site_type
    copied = atoms.copy()
    sliced = atoms[1:]
    assert copied.info[EMBEDDING_HOST] is h
    assert sliced.info[EMBEDDING_HOST] is h
    assert copied.sites[0] is not atoms.sites[0]
    assert copied.sites[0].site_type is not original_type
    assert sliced.sites[0] is not atoms.sites[1]
    assert sliced.sites[0].atoms is sliced
    assert sliced.sites[0].index == 0
    np.testing.assert_array_equal(copied.arrays[EMBEDDING_ARRAY], atoms.arrays[EMBEDDING_ARRAY])
    np.testing.assert_array_equal(sliced.arrays[EMBEDDING_ARRAY], atoms.arrays[EMBEDDING_ARRAY][1:])

    result = atoms.repeat((2, 1, 1))
    assert result.info[EMBEDDING_HOST] is h
    assert len({id(s) for s in result.sites}) == 4
    assert all(site.atoms is result for site in result.sites)
    np.testing.assert_array_equal(result.arrays[EMBEDDING_ARRAY][:, 1:4],
                                  [[0, 0, 0], [0, 0, 0], [1, 0, 0], [1, 0, 0]])
    np.testing.assert_allclose(result.sites[2].embedding.displacement, [0.08, 0, 0])
    np.testing.assert_allclose(result.sites[2].embedding.reference_position, [2, 0, 0])
    assert result.sites[2] is not result.sites[0]
    assert result.sites[2].site_type is result.sites[0].site_type

    empty = atoms.repeat((0, 1, 1))
    assert len(empty) == 0
    assert empty.arrays[EMBEDDING_ARRAY].shape == (0, 6)
    before = atoms.positions.copy()
    with pytest.raises(ValueError, match="non-embedded"):
        atoms.extend(SPRKKRAtoms("Cu"))
    atoms.cell[0, 0] = 2.3
    with pytest.raises(ValueError, match="commensurate"):
        atoms *= (2, 1, 1)
    assert len(atoms) == 2
    np.testing.assert_array_equal(atoms.positions, before)


def test_zero_dimensional_atoms_without_host_cannot_make_potential():
    from ...potentials.potentials import Potential

    atoms = Atoms("Fe", positions=[[0, 0, 0]], pbc=False)
    with pytest.raises(ValueError, match="sprkkr_embedding_host"):
        Potential.from_atoms(atoms)


def test_embedded_occupation_accepts_native_atomic_types_and_symbols():
    from ..atomic_types import AtomicType

    reference = host()
    atoms = SPRKKRAtoms.from_embedding(reference, [
        (0, (0, 0, 0), {AtomicType("Fe"): 0.25, "Ni": 0.75}),
        (1, (0, 0, 0), {AtomicType("Vc"): 1.0}),
    ])
    assert atoms.sites[0].occupation.to_dict(True) == {"Fe": 0.25, "Ni": 0.75}
    assert atoms.sites[1].occupation.to_dict(True) == {"X": 1.0}
    assert atoms.get_chemical_symbols() == ["Ni", "X"]
