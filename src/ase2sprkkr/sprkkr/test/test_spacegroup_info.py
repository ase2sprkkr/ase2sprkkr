from unittest.mock import patch

import numpy as np
import pytest
from ase.build import bulk

from ..atoms_region import AtomsRegion
from ..spacegroup_info import SpacegroupInfoBlock
from ..sprkkr_atoms import SPRKKRAtoms, SpacegroupInfo


class TestSpacegroupInfo:
    def test_spacegroup_info(self):
        atoms = bulk("NaCl", "rocksalt", a=5.64)
        sgi = SpacegroupInfo(atoms)
        np.testing.assert_array_equal(sgi.equivalent_sites, [0, 1])
        assert sgi.spacegroup_number() == 225
        assert sgi.dataset.number == 225

        atoms = SPRKKRAtoms(atoms, symmetry=True)
        atoms.spacegroup_info.recompute(atomic_kinds=np.array([2, 2]), symmetry=True)
        assert atoms.sites[0].site_type is atoms.sites[1].site_type

        atoms = SPRKKRAtoms("ION")
        atoms.set_positions(np.arange(9).reshape((3, 3)))
        sgi = SpacegroupInfo(atoms)
        assert sgi.dataset is False
        np.testing.assert_array_equal(sgi.equivalent_sites, [0, 1, 2])

    @pytest.mark.parametrize("fail", [False, True])
    def test_nested_block_updating(self, fail):
        sgi = SpacegroupInfo(SPRKKRAtoms("H"))
        from contextlib import nullcontext
        with patch.object(SpacegroupInfoBlock, "recompute") as recompute:
            with (pytest.raises(RuntimeError, match="boom") if fail else nullcontext()):
                with sgi.block_updating():
                    with sgi.block_updating():
                        sgi.recompute(init=True, copy=True, consider_old=False,
                                      precision=1e-7, angular_precision=2e-7)
                        block = sgi._block
                        assert block.init and block.copy and block.update_info and block.do
                        assert not block.consider_old
                        assert block.precision == 1e-7 and block.angular_precision == 2e-7
                        with pytest.raises(NotImplementedError):
                            sgi.recompute(atomic_kinds=np.array([0]))
                        recompute.assert_not_called()
                        if fail:
                            raise RuntimeError("boom")
                    recompute.assert_not_called()
            assert sgi._block is None
            recompute.assert_called_once_with(sgi)
            with sgi.block_updating():
                pass
            assert sgi._block is None and recompute.call_count == 2

    def test_spacegroup_kinds_repair_and_site_type_changes(self):
        atoms = SPRKKRAtoms("NaCl", symmetry=False)
        _ = atoms.sites
        sgi = atoms.spacegroup_info

        assert sgi.check_spacegroup_kinds()
        kinds = atoms.arrays["spacegroup_kinds"].copy()

        with patch.object(atoms, "set_array", wraps=atoms.set_array) as set_array:
            sgi.update_spacegroup_kinds(if_required=True)
            set_array.assert_not_called()

        kind = str(int(kinds[0]))
        del atoms.info["occupancy"][kind]
        assert not sgi.check_spacegroup_kinds()

        sgi.update_spacegroup_kinds(if_required=True)

        assert sgi.check_spacegroup_kinds()
        np.testing.assert_array_equal(atoms.arrays["spacegroup_kinds"], kinds)
        assert kind in atoms.info["occupancy"]

        sites = atoms.sites
        sgi._dataset = object()

        sites[1].site_type = sites[0].site_type

        assert sgi._dataset is None
        assert sgi.check_spacegroup_kinds()
        np.testing.assert_array_equal(atoms.arrays["spacegroup_kinds"], [0, 0])
        assert list(atoms.info["occupancy"]) == ["0"]

    def test_region_info_is_cached_and_dataset_is_refreshed(self):
        atoms = SPRKKRAtoms(
            "HHe",
            positions=[[0.0, 0.0, 0.0], [0.0, 0.0, 0.5]],
            cell=np.eye(3),
            pbc=False,
            symmetry=False,
        )
        region = AtomsRegion("left", slice(0, 1), np.eye(3), [False, False, False], atoms=atoms)
        sgi = atoms.spacegroup_info

        info = sgi.info_for_region(region)
        assert info is sgi.info_for_region(region)
        assert info.for_atoms is region
        assert info.dataset is False

        info._dataset = object()
        sgi.recompute()

        assert sgi.info_for_region(region) is info
        assert info.dataset is False


    @pytest.mark.parametrize("symmetry", [False, True])
    def test_partial_sites_inherit_existing_symmetric_site_type(self, symmetry):
        atoms = SPRKKRAtoms(
            bulk("Fe", "bcc", a=2.87, cubic=True), symmetry=symmetry,
        )
        old = atoms.sites.copy()
        assert (old[0].site_type is old[1].site_type) is symmetry
        original_type = old[1].site_type
        old[1].magnetisation[:] = [0.42, -0.19]
        partial = old.copy()
        partial[0] = 0  # first representative is unknown
        atoms.set_array("sprkkr_sites_data", partial)

        from ..symmetry import analyze_symmetry
        assert analyze_symmetry(atoms).dataset is not None
        assert atoms.arrays["sprkkr_sites_data"][0] == 0
        assert atoms.arrays["sprkkr_sites_data"][1] is old[1]
        if not symmetry:
            return

        atoms.spacegroup_info.recompute(consider_old=True, copy=True)
        restored = atoms.sites
        assert restored[0].site_type is restored[1].site_type
        assert restored[0].site_type is not original_type
        assert restored[0].occupation.to_dict(True) == {"Fe": 1.0}
        np.testing.assert_allclose(restored[0].magnetisation, [0.42, -0.19])
        np.testing.assert_allclose(restored[1].magnetisation, [0.42, -0.19])
        assert restored[1] is not old[1]

    def test_regions_separate_memberships_but_preserve_internal_equivalence(self):
        atoms = SPRKKRAtoms(
            bulk("Fe", "bcc", a=2.87, cubic=True).repeat((2, 1, 1)),
            symmetry=True,
        )
        for name, selector in (
            ("left", slice(0, 2)), ("right", slice(2, 4)),
        ):
            atoms.add_region(
                AtomsRegion(
                    name, selector, atoms.cell.array, [True, True, True],
                    atoms=atoms, add=False,
                )
            )
        sites = atoms.sites
        # Symmetry within a region must remain, between regions must not.
        assert sites[0].site_type is sites[1].site_type
        assert sites[2].site_type is sites[3].site_type
        assert sites[0].site_type is not sites[2].site_type
        assert atoms.spacegroup_info.check_spacegroup_kinds()

    @pytest.mark.parametrize("copy", [False, True])
    @pytest.mark.parametrize("symmetry", [False, True])
    def test_recompute_unregisters_replaced_sites(self, copy, symmetry):
        atoms = SPRKKRAtoms(
            bulk("Fe", "bcc", a=2.87, cubic=True), symmetry=symmetry,
        )
        original = atoms.sites.copy()
        original_types = [site.site_type for site in original]
        magnetic = copy and symmetry
        if magnetic:
            assert original_types[0] is original_types[1]
            original[0].magnetisation[:] = [0.6, 0.1]
            original[1].magnetisation[:] = [-0.2, 0.8]
        atoms.spacegroup_info.recompute(consider_old=True, copy=copy)
        if magnetic:
            assert atoms.sites[0].site_type is not atoms.sites[1].site_type
            np.testing.assert_allclose([site.magnetisation for site in atoms.sites], [[0.6, 0.1], [-0.2, 0.8]])
        assert all(new is not old for new, old in zip(atoms.sites, original))
        for site, site_type in zip(original, original_types):
            assert site not in site_type.sites
        for site in atoms.sites:
            assert site in site.site_type.sites
            expected = {s for s in atoms.sites if s.site_type is site.site_type}
            assert site.site_type.sites == expected

    @pytest.mark.parametrize("operation", ["slice", "repeat", "extend", "add"])
    def test_derived_atoms_do_not_unregister_source_sites(self, operation):
        atoms = (SPRKKRAtoms(symbols="NK", pbc=True, cell=[[1, 0, 0], [0, 1, 1], [0, 0, 1]])
                 if operation == "add" else SPRKKRAtoms(bulk("Fe", "bcc", a=2.87, cubic=True)))
        original = atoms.sites.copy()
        site_types = [site.site_type for site in original]

        if operation == "slice":
            derived = atoms[:1]
        elif operation == "repeat":
            derived = atoms.repeat((2, 1, 1))
        elif operation == "extend":
            derived = atoms.copy()
            derived.extend(atoms)
        else:
            assert site_types[0] is not site_types[1]
            combined = atoms + atoms
            assert len(combined) == 4
            assert combined.sites[0] is not original[0]
            assert combined.sites[0].site_type is not site_types[0]
            derived = combined[:2]
            assert derived.sites[0] is not combined.sites[0]
            assert derived.sites[0].site_type is not combined.sites[0].site_type

        derived.spacegroup_info.recompute()
        for site, site_type in zip(original, site_types):
            assert site.site_type is site_type
            assert site in site_type.sites
        for site in derived.sites:
            assert site.site_type.atoms is derived
            assert site in site.site_type.sites
