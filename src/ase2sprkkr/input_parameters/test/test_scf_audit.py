"""SCF native algorithm and input-domain regressions."""
import io
import numpy as np
import pytest
from ..input_parameters import InputParameters


def parameters():
    p = InputParameters.create("SCF")
    p.CONTROL.POTFIL.set("Fe.pot")
    return p


def test_cluster_centre_object_references_are_written_as_native_numbers():
    from ...sprkkr.sprkkr_atoms import SPRKKRAtoms

    atoms = SPRKKRAtoms(
        "FeNi", positions=[[0, 0, 0], [1, 1, 1]], cell=[3, 3, 3],
        pbc=True, symmetry=False,
    )
    atoms.sites[0].occupation = {"Fe": 0.5, "Co": 0.5}
    p = parameters()
    for option, value, expected in (("IQCNTR", atoms.sites[1], 2),
                                    ("ITCNTR", atoms.sites[1].occupation.atomic_type("Ni"), 3)):
        p.TAU[option].set(value)
        with pytest.raises(ValueError, match="requires atoms"):
            p.save_to_file(io.StringIO())
        for selected, number in ((value, expected), (1, 1)):
            p.TAU[option].set(selected)
            output = io.StringIO()
            p.save_to_file(output, atoms)
            assert p._definition.read_from_string(output.getvalue()).TAU[option]() == number
        p.TAU[option].clear()


def test_cluster_site_reference_follows_2d_potfil_order_on_each_write():
    from ase.cell import Cell
    from ase.units import Bohr
    from ...potentials.potential_base import Potential
    from ...sprkkr.atoms_region import AtomsRegion
    from ...sprkkr.sprkkr_atoms import SPRKKRAtoms

    atoms = SPRKKRAtoms(
        "Fe4", positions=[[0, 0, 1], [0, 0, 0], [0, 0, 2], [0, 0, 4]],
        cell=[2, 2, 6], pbc=(True, True, False), symmetry=False,
    )
    atoms.set_regions([
        AtomsRegion("left", slice(0, 2), Cell.new([2, 2, 2])),
        AtomsRegion("central", slice(2, 3), Cell.new([2, 2, 2]), pbc=(True, True, False)),
        AtomsRegion("right", slice(3, 4), Cell.new([2, 2, 2])),
    ])
    p = parameters()
    p.TAU.IQCNTR = atoms.sites[0]
    p.set_from_atoms(atoms)
    assert p.TAU.IQCNTR.result == 2
    potential = Potential.from_atoms(atoms)
    potential.set_from_atoms()
    positions = potential.SITES.SCALED_ATOMIC_POSITIONS()
    scale = potential.LATTICE.ALAT() * Bohr * potential.SITES.BASSCALE()
    np.testing.assert_allclose(positions * scale, atoms.positions[[1, 0, 2, 3]])
    np.testing.assert_allclose(positions[p.TAU.IQCNTR.result - 1] * scale, atoms.positions[0])

    atoms.positions[0, 2] = -1
    p.set_from_atoms(atoms)
    assert p.TAU.IQCNTR.result == 1
    potential.set_from_atoms()
    positions = potential.SITES.SCALED_ATOMIC_POSITIONS()
    np.testing.assert_allclose(positions * scale, atoms.positions)
