import numpy as np
import pytest

from ..sites import Site
from ..sprkkr_atoms import SPRKKRAtoms
from ..atoms_region import AtomsRegion


class TestSPRKKRAtomsCopyOwnership:
    @pytest.mark.parametrize("shallow", [False, True])
    def test_copy_detaches_editable_containers(self, shallow):
        atoms = SPRKKRAtoms("Fe2", positions=[[0, 0, 0], [1, 0, 0]],
                            cell=[2, 2, 2], symmetry=False)
        atoms.sites[1].site_type = atoms.sites[0].site_type
        site = atoms.sites[0]
        assert [s.index for s in atoms.sites] == [0, 1]
        original = site.atomic_type(0)
        original_coordinates = original.mesh.coors
        original.mesh.set_fullpot((1, 2, 1, [3]))
        original.potential = np.ones((2, len(original.mesh)))
        original.charge = np.ones(len(original.mesh))
        original.moments = (1., 2., 3., 4., 5.)
        original.magnetisation[:] = [1., 2., 3.]
        site.magnetisation[:] = [4., 5.]
        target = SPRKKRAtoms("Fe2", positions=atoms.positions, symmetry=False)
        sites = Site.copy_sites(atoms.sites, target)
        assert sites[0].site_type is sites[1].site_type
        assert sites[0].site_type.atoms is target
        assert sites[0].site_type is not site.site_type
        copied = atoms.copy(shallow=shallow)
        edited = copied.sites[0].atomic_type(0)

        assert copied.sites[0].site_type is copied.sites[1].site_type
        assert copied.sites[0].site_type is not atoms.sites[0].site_type
        assert edited is not original
        assert copied.sites[0].site_type.atoms is copied
        assert edited.mesh is copied.sites[0].site_type.mesh
        assert edited.mesh is not original.mesh
        assert not np.shares_memory(edited.mesh.coors, original_coordinates)
        edited.mesh.fullpot.jrcut[0] = 2
        assert original.mesh.fullpot.jrcut == [3]
        assert edited.potential is not original.potential
        assert edited.potential.mesh is edited.mesh
        assert edited.charge is not original.charge
        assert edited.charge.mesh is edited.mesh
        for name in ("potential", "charge"):
            assert np.shares_memory(getattr(edited, name).raw_value, getattr(original, name).raw_value) == shallow
        assert edited.moments is not original.moments
        assert edited.magnetisation is not original.magnetisation
        assert copied.sites[0].magnetisation is not site.magnetisation
        edited.moments.smt = 30.
        edited.magnetisation[0] = 40.
        copied.sites[0].magnetisation[0] = 50.
        assert original.moments.smt == 3.
        assert original.magnetisation[0] == 1.
        assert site.magnetisation[0] == 4.
        edited.charge.raw_value[0] = 20.
        assert original.charge.raw_value[0] == (20. if shallow else 1.)
        edited.charge.raw_value[0] = 1.

        copied.positions[0, 0] = 10
        copied.cell[0, 0] = 20
        copied.sites[0].site_type.occupation.set({"Cu": 1.0})
        assert atoms.positions[0, 0] == 0
        assert atoms.cell[0, 0] == 2
        assert original.symbol == "Fe"
        assert atoms.sites[0].atomic_type(0) is original

        # Replacing a radial value is local; an in-place array write is shared.
        edited.charge = np.zeros(len(edited.mesh))
        np.testing.assert_array_equal(original.charge.raw_value, 1)
        edited.potential.raw_value[0, 0] = 30
        assert original.potential.raw_value[0, 0] == (30 if shallow else 1)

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
