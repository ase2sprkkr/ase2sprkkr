import numpy as np
import pytest

from ..sites import Site
from ..sprkkr_atoms import SPRKKRAtoms
from ..atoms_region import AtomsRegion


class TestSPRKKRAtomsCopyOwnership:
    @pytest.mark.parametrize("shallow", (False, True))
    def test_copy_owns_editable_state_and_controls_radial_sharing(self, shallow):
        atoms = SPRKKRAtoms("Fe2", positions=[[0, 0, 0], [1, 0, 0]],
                            cell=[2, 2, 2], symmetry=False)
        first, second = atoms.sites
        second.site_type = first.site_type
        original = first.atomic_type(0)
        original.mesh.set_fullpot((1, 2, 1, [3]))
        original.potential = np.ones((2, len(original.mesh)))
        original.charge = np.ones(len(original.mesh))
        original.moments = (1., 2., 3., 4., 5.)
        original.magnetisation[:] = [1., 2., 3.]
        first.magnetisation[:] = [4., 5.]

        copied = atoms.copy(shallow=shallow)
        site = copied.sites[0]
        edited = site.atomic_type(0)
        assert site.site_type is copied.sites[1].site_type
        assert site.site_type is not first.site_type
        assert site.site_type.atoms is copied
        assert edited is not original
        assert edited.mesh is site.site_type.mesh
        assert edited.mesh is not original.mesh
        assert not np.shares_memory(edited.mesh.coors, original.mesh.coors)
        edited.mesh.fullpot.jrcut[0] = 2
        assert original.mesh.fullpot.jrcut == [3]
        for name in ("potential", "charge"):
            value, source = getattr(edited, name), getattr(original, name)
            assert value is not source and value.mesh is edited.mesh
            assert np.shares_memory(value.raw_value, source.raw_value) == shallow

        edited.potential.raw_value[0, 0] = 10
        edited.charge.raw_value[0] = 20
        edited.moments.smt = 30
        edited.magnetisation[0] = 40
        site.magnetisation[0] = 50
        assert original.potential.raw_value[0, 0] == (10 if shallow else 1)
        assert original.charge.raw_value[0] == (20 if shallow else 1)
        assert original.moments.smt == 3
        assert original.magnetisation[0] == 1
        assert first.magnetisation[0] == 4

        edited.charge = np.zeros(len(edited.mesh))
        assert original.charge.raw_value[0] == (20 if shallow else 1)
        copied.positions[0, 0] = 10
        copied.cell[0, 0] = 20
        site.site_type.occupation.set({"Cu": 1.0})
        assert atoms.positions[0, 0] == 0
        assert atoms.cell[0, 0] == 2
        assert first.atomic_type(0) is original and original.symbol == "Fe"

    def test_copy_preserves_regions_and_independent_region_caches(self):
        atoms = SPRKKRAtoms("Fe2", positions=[[0, 0, 0], [0, 0, 1]],
                            cell=[2, 2, 2], symmetry=False)
        region = AtomsRegion("left", np.array([0]), atoms.cell.copy(), atoms=atoms)
        original_info = region.spacegroup_info
        copied = atoms.copy()
        copied_region = copied.regions["left"]

        assert copied_region is not region
        assert copied_region.atoms is copied
        assert copied_region.spacegroup_info is not original_info
        assert copied_region.spacegroup_info.info is copied.spacegroup_info
        np.testing.assert_array_equal(copied_region.cell, region.cell)
        copied_region.slice[0] = 1
        copied_region.incomplete_cell[0, 0] = 10
        np.testing.assert_array_equal(region.slice, [0])
        assert region.incomplete_cell[0, 0] == 2

    def test_copy_preserves_symmetry_before_site_initialization(self):
        atoms = SPRKKRAtoms("Fe", symmetry=False)
        copied = atoms.copy()
        assert not copied.are_sites_inited()
        assert copied.symmetry is False

    def test_copy_sites_preserves_sharing_without_reusing_source_types(self):
        atoms = SPRKKRAtoms("Fe2", positions=[[0, 0, 0], [1, 0, 0]], symmetry=False)
        atoms.sites[1].site_type = atoms.sites[0].site_type
        original_type = atoms.sites[0].site_type
        target = SPRKKRAtoms("Fe2", positions=atoms.positions, symmetry=False)

        copied_sites = Site.copy_sites(atoms.sites, target)
        assert copied_sites[0].site_type is copied_sites[1].site_type
        assert copied_sites[0].site_type.atoms is target
        assert copied_sites[0].site_type is not original_type
