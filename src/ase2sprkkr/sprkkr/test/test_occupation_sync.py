import numpy as np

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


def test_occupation_mutations_keep_ase_state_synchronized(monkeypatch):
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

    site.occupation = {"Na": 1.0}
    site_type = site.site_type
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

    assert all(site.occupation.as_dict == {"Na": 0.25, "K": 0.75} for site in sites)
    sites[1].site_type = sites[0].site_type
    atoms.set_array("spacegroup_kinds", np.array([7, 7], dtype=int))
    atoms.info["occupancy"] = {}
    sites[0].site_type.occupation = {"Na": 0.75, "Cl": 0.25}
    assert set(atoms.info["occupancy"]) == {"7"}
    assert all(SiteType._ase_occupation(atoms, i) == atoms.info["occupancy"]["7"] for i in (0, 1))
