import copy
import pickle

import numpy as np
import pytest
from ase import Atoms
from ase.build import bulk

from ..sprkkr_atoms import SPRKKRAtoms


class CustomAtoms(Atoms):
    def custom_method(self):
        return "custom"


@pytest.fixture(scope="module")
def licl_supercell():
    # The bulk crystal is expensive to construct; site symmetry and
    # occupation tests each work with their own pristine ASE copy.
    return bulk("LiCl", "rocksalt", a=5.64) * (2, 1, 1)


def promoted_custom_atoms():
    atoms = CustomAtoms("Na")
    atoms.custom_state = {"values": [1, 2]}
    SPRKKRAtoms.promote_ase_atoms(atoms, symmetry=False)
    return atoms


class TestSPRKKRAtoms:
    def test_promoted_subclass_cache_pickle_and_copy(self):
        first = promoted_custom_atoms()
        second = promoted_custom_atoms()
        promoted_class = type(first)

        assert promoted_class is type(second)
        assert promoted_class.__mro__[1:3] == (CustomAtoms, SPRKKRAtoms)
        assert first.custom_method() == "custom"

        restored = pickle.loads(pickle.dumps(first))
        assert type(restored) is promoted_class
        assert restored.custom_method() == "custom"
        assert restored.custom_state == first.custom_state
        assert restored.symmetry is False

        shallow = copy.copy(first)
        deep = copy.deepcopy(first)
        ase_copy = first.copy()
        assert type(shallow) is promoted_class
        assert type(deep) is promoted_class
        assert type(ase_copy) is promoted_class
        assert shallow.custom_state is first.custom_state
        assert deep.custom_state == first.custom_state
        assert deep.custom_state is not first.custom_state

    @pytest.mark.parametrize("promoted", (False, True))
    def test_extend(self, promoted):
        cls = SPRKKRAtoms if promoted else Atoms
        atoms = cls("NaCl", cell=[2, 2, 2], positions=[[0, 0, 0], [0, 1, 0]])
        added = SPRKKRAtoms("Na", cell=[2, 2, 2], positions=[[1, 0, 0]])
        original = atoms.sites[0].site_type if promoted else None
        added_type = added.sites[0].site_type
        atoms.extend(added)
        SPRKKRAtoms.promote_ase_atoms(atoms)
        if promoted:
            assert atoms.sites[0].site_type is original
        assert atoms.sites[2].site_type is not added_type
        assert atoms.sites[2] is not added.sites[0]

    def test_extend_spacegroup_kinds(self):
        atoms = SPRKKRAtoms("NaCl")
        atoms.arrays["spacegroup_kinds"] = np.array([0, 1])
        atoms.info["occupancy"] = {
            "0": {"Na": 1.0},
            "1": {"Cl": 1.0},
        }

        added = SPRKKRAtoms("NaCl")
        added.arrays["spacegroup_kinds"] = np.array([0, 1])
        added.info["occupancy"] = {
            "0": {"Na": 0.5, "K": 0.5},
            "1": {"Cl": 0.5, "I": 0.5},
        }

        atoms.extend(added)

        np.testing.assert_array_equal(atoms.arrays["spacegroup_kinds"], [0, 1, 2, 3])
        assert atoms.info["occupancy"]["0"] == {"Na": 1.0}
        assert atoms.info["occupancy"]["1"] == {"Cl": 1.0}
        assert atoms.info["occupancy"]["2"] == {"Na": 0.5, "K": 0.5}
        assert atoms.info["occupancy"]["3"] == {"Cl": 0.5, "I": 0.5}

        atoms = SPRKKRAtoms("Na")
        atoms.arrays["spacegroup_kinds"] = np.array([0])
        added = SPRKKRAtoms("Cl")
        added.arrays["spacegroup_kinds"] = np.array([0])

        atoms.extend(added)

        np.testing.assert_array_equal(atoms.arrays["spacegroup_kinds"], [0, 1])

    def test_atoms(self):
        atoms = Atoms("NaCl")
        atoms.set_cell([[2, 0, 0], [0, 2, 0], [0, 0, 2]])
        atoms.set_positions([[0, 0, 0], [0, 1, 0]])
        atoms.info["occupancy"] = {0: {"Na": 1.0}, 1: {"Cl": 0.4, "I": 0.6}}
        atoms.arrays["spacegroup_kinds"] = np.asarray([0, 1])

        assert str(atoms.symbols) == "NaCl"
        SPRKKRAtoms.promote_ase_atoms(atoms)
        assert type(atoms) is SPRKKRAtoms
        assert len(atoms.sites) == 2
        assert len(atoms.sites[0].occupation) == 1
        assert len(atoms.sites[1].occupation) == 2
        assert atoms.sites[1].occupation["Cl"] == 0.4
        assert str(atoms.symbols) == "NaI"
        assert atoms.sites[0].occupation.as_dict == {"Na": 1}
        assert atoms.sites[1].occupation.as_dict == {"Cl": 0.4, "I": 0.6}
        assert atoms.info["occupancy"]["1"] == {"Cl": 0.4, "I": 0.6}

        atoms.sites[1].site_type = atoms.sites[0].site_type
        atoms.compute_sites_symmetry()

    def test_symmetry(self, licl_supercell):
        atoms = licl_supercell.copy()
        SPRKKRAtoms.promote_ase_atoms(atoms)

        def shared(expected):
            first, second = atoms.sites[1], atoms.sites[3]
            assert (first.site_type is second.site_type) == expected
            assert first is not second

        shared(True)
        atoms.symmetry = False
        shared(False)
        atoms.symmetry = True
        shared(True)
        atoms.sites[3].site_type = atoms.sites[3].site_type.copy()
        atoms.symmetry = True
        shared(False)
        atoms.compute_sites_symmetry()
        shared(True)
        atoms.symmetry = False
        shared(False)
        atoms.sites[3].site_type = atoms.sites[1].site_type
        atoms.symmetry = False
        shared(True)
        atoms.breaks_sites_symmetry()
        shared(False)

        atoms = licl_supercell.copy()
        SPRKKRAtoms.promote_ase_atoms(atoms, symmetry=False)
        shared(False)
        SPRKKRAtoms.promote_ase_atoms(atoms)
        shared(False)
        SPRKKRAtoms.promote_ase_atoms(atoms, symmetry=True)
        shared(True)

    @pytest.mark.parametrize("mixed", (False, True))
    def test_occupancy(self, licl_supercell, mixed):
        atoms = licl_supercell.copy()
        atoms.info["occupancy"] = {
            0: {"Li": 1},
            1: {"Cl": 0.5, "I": 0.5} if mixed else {"Cl": 1},
            2: {"Cl": 1},
        }
        atoms.arrays["spacegroup_kinds"] = np.array([0, 1, 0, 2 if mixed else 1])
        SPRKKRAtoms.promote_ase_atoms(atoms)
        assert (atoms.sites[1].site_type is atoms.sites[3].site_type) == (not mixed)
        if mixed:
            assert atoms.sites[1].occupation.as_dict == {"Cl": 0.5, "I": 0.5}
