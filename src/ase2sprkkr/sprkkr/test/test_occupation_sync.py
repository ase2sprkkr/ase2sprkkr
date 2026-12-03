import numpy as np
from ase.build import bulk

from ..sprkkr_atoms import SPRKKRAtoms
from ..sites import SiteType


def assert_canonical_occupation(atoms, expected, symbol):
    site = atoms.sites[0]
    kind = str(int(atoms.arrays["spacegroup_kinds"][0]))
    assert site.occupation.to_dict(True) == expected
    assert atoms.symbols[0] == symbol
    assert atoms.numbers[0] == site.occupation.primary_atomic_number
    assert atoms.info["occupancy"][kind] == expected
    reconstructed = SiteType.creator(atoms)(0)
    assert reconstructed.occupation.to_dict(True) == expected
    assert reconstructed.occupation.primary_atomic_number == atoms.numbers[0]


def test_occupation_mutations_keep_ase_state_synchronized():
    atoms = SPRKKRAtoms("Na", symmetry=False)
    site = atoms.sites[0]
    site.occupation = {"Na": 0.6, "K": 0.4}
    assert_canonical_occupation(atoms, {"Na": 0.6, "K": 0.4}, "Na")
    site.occupation.set({"Na": 0.7, "K": 0.3})
    assert_canonical_occupation(atoms, {"Na": 0.7, "K": 0.3}, "Na")
    site.occupation.replace_type("Na", "Cl")
    assert_canonical_occupation(atoms, {"Cl": 0.7, "K": 0.3}, "Cl")
    site.occupation["Cl"] = 0.0
    assert_canonical_occupation(atoms, {"Cl": 0.0, "K": 1.0}, "K")
    site.occupation.clean()
    assert_canonical_occupation(atoms, {"K": 1.0}, "K")
    site.occupation.add("Na", 0.25)
    assert_canonical_occupation(atoms, {"K": 0.75, "Na": 0.25}, "K")
    del site.occupation["K"]
    assert_canonical_occupation(atoms, {"Na": 0.25, "X": 0.75}, "Na")


def test_site_type_occupation_update_is_incremental(monkeypatch):
    atoms = bulk("LiCl", "rocksalt", a=5.64) * (2, 1, 1)
    SPRKKRAtoms.promote_ase_atoms(atoms)
    sites = atoms.sites

    site_type = sites[1].site_type
    indexes = site_type.index()
    kinds_before = atoms.arrays["spacegroup_kinds"].copy()
    kind = int(kinds_before[indexes[0]])
    assert np.all(kinds_before[indexes] == kind)

    def full_rebuild_must_not_run(*args, **kwargs):
        raise AssertionError("ordinary occupation mutation rebuilt spacegroup kinds")

    monkeypatch.setattr(atoms.spacegroup_info, "update_spacegroup_kinds", full_rebuild_must_not_run)

    site_type.occupation.replace_type("Cl", "I")

    np.testing.assert_array_equal(atoms.arrays["spacegroup_kinds"], kinds_before)
    assert np.all(atoms.numbers[indexes] == 53)
    assert atoms.info["occupancy"][str(kind)] == {"I": 1.0}


def test_site_type_update_rebuilds_missing_kind_mapping(monkeypatch):
    atoms = SPRKKRAtoms("Na")
    site_type = atoms.sites[0].site_type
    del atoms.arrays["spacegroup_kinds"]

    called = []
    original = atoms.spacegroup_info.update_spacegroup_kinds

    def record_rebuild(*args, **kwargs):
        called.append(kwargs)
        return original(*args, **kwargs)

    monkeypatch.setattr(atoms.spacegroup_info, "update_spacegroup_kinds", record_rebuild)

    site_type.occupation.replace_type("Na", "Cl")

    assert called == [{"if_required": True}]
    assert_canonical_occupation(atoms, {"Cl": 1.0}, "Cl")


def test_occupation_reader_uses_spacegroup_kind_not_atom_index():
    atoms = SPRKKRAtoms(
        "Na2",
        positions=[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]],
        cell=[3.0, 3.0, 3.0],
        pbc=True,
        symmetry=False,
    )
    atoms.arrays["spacegroup_kinds"] = np.array([7, 7])
    atoms.info["occupancy"] = {"7": {"Na": 0.25, "K": 0.75}}

    sites = atoms.sites

    assert sites[0].occupation.as_dict == {"Na": 0.25, "K": 0.75}
    assert sites[1].occupation.as_dict == {"Na": 0.25, "K": 0.75}
