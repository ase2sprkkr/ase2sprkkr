"""Regressions from a real CLUSCF output potential and its periodic host."""

from pathlib import Path

import numpy as np
import pytest

from ..cluster_potentials import EmbeddedPotential
from .test_restart_scf import check_native_numeric_blocks
from ..potential_base import Potential
from ...sprkkr.calculator import SPRKKR


EXAMPLES = Path(__file__).parent.parent / "examples"
CLUSTER = EXAMPLES / "Fe3CoFe3.clu.iterating.pot"
HOST = EXAMPLES / "Fe3CoFe3.host.pot"


@pytest.mark.smoke
def test_computed_cluster_atoms_and_radial_restart_round_trip(tmp_path):
    host = Potential.from_file(HOST)
    cluster = Potential.from_file(CLUSTER, atoms=False, host=host)
    check_native_numeric_blocks(cluster)
    assert isinstance(cluster, EmbeddedPotential)
    assert cluster.SCF_INFO.SCFSTATUS() == "ITERATING"
    assert cluster.SCF_INFO.SCF_ITER() == 34
    np.testing.assert_array_equal(cluster.SCF_INFO.NE(), [32, 0])
    assert cluster.LATTICE.SYSDIM() == "3D"
    assert cluster.LATTICE.SYSTYPE() == "EMBEDDED-CLUSTER"
    assert cluster.GLOBAL_SYSTEM_PARAMETER.NQCLU() == 7
    assert cluster.GLOBAL_SYSTEM_PARAMETER.NTCLU() == 3
    assert cluster.GLOBAL_SYSTEM_PARAMETER.NMCLU() == 0
    for name in ("POTENTIAL", "CHARGE", "MOMENTS"):
        assert [block.TYPE() for block in getattr(cluster, name).values()] == [3, 4, 5]
    atoms = cluster.atoms

    assert len(atoms) == 7
    assert str(atoms.symbols) == "Fe3CoFe3"
    assert atoms.embedding_host is host
    for index, site in enumerate(atoms.sites):
        local_type = int(cluster.OCCUPATION.DATA()[index]["ITCLU CONC"][0][0])
        atomic_type = next(iter(site.occupation))
        np.testing.assert_allclose(
            atomic_type.potential.raw_value, cluster.POTENTIAL[local_type - 1].DATA()
        )
        np.testing.assert_allclose(
            atomic_type.charge.raw_value, cluster.CHARGE[local_type - 1].DATA()
        )

    source = cluster
    copies = []
    for shallow in (False, True):
        copied = atoms.copy(shallow=shallow)

        assert copied is not atoms
        assert copied.embedding_host is host
        assert copied.has_potential()
        assert copied.potential is not source
        assert copied.potential.atoms is copied
        assert copied.potential.host is host
        assert Potential.from_atoms(copied) is copied.potential
        np.testing.assert_array_equal(copied.potential.OCCUPATION.DATA(), source.OCCUPATION.DATA())
        assert copied.sites[0].site_type is not copied.sites[1].site_type
        assert copied.sites[0].atomic_type(0) is copied.sites[1].atomic_type(0)
        assert copied.sites[0].atomic_type(0) is not atoms.sites[0].atomic_type(0)
        assert copied.sites[0].site_type.mesh is copied.sites[1].site_type.mesh
        assert copied.sites[0].site_type.mesh is not atoms.sites[0].site_type.mesh
        copies.append(copied)

    copied = copies[0]
    copied.sites[0].atomic_type(0).potential.raw_value[0, 0] += 1
    prepared = SPRKKR(atoms=copied).prepare(
        directory=tmp_path, input_file="restart.inp", potential_file="host.pot",
        output_file=False, empty_spheres=False,
    )
    try:
        written = EmbeddedPotential.from_file(prepared.cluster_potential_file, host=host)
        assert written.GLOBAL_SYSTEM_PARAMETER.NTCLU() == 3
        np.testing.assert_array_equal(written.SCF_INFO.NE(), [32, 0])
        np.testing.assert_allclose(written.atoms.positions, atoms.positions)
        # Native numbering may change; compare the actual site-associated data.
        assert written.LATTICE.SYSTYPE() == source.LATTICE.SYSTYPE()
        for original, saved in zip(copied.sites, written.atoms.sites):
            original_type = original.atomic_type(0)
            saved_type = saved.atomic_type(0)
            assert saved_type.label == original_type.label
            np.testing.assert_allclose(saved_type.potential.raw_value, original_type.potential.raw_value)
            np.testing.assert_allclose(saved_type.charge.raw_value, original_type.charge.raw_value)
            assert saved_type.moments.as_tuple() == original_type.moments.as_tuple()
        assert written.atoms.sites[0].atomic_type(0) is written.atoms.sites[1].atomic_type(0)
    finally:
        prepared.close()

    for shallow, copied in zip((False, True), copies):
        copied.sites[0].atomic_type(0).potential.raw_value[0, 0] = 123.0
        assert (atoms.sites[0].atomic_type(0).potential.raw_value[0, 0] == 123.0) == shallow
        copied.potential.POTENTIAL[0].DATA()[0, 0] = 456.0
        assert (source.POTENTIAL[0].DATA()[0, 0] == 456.0) == shallow
