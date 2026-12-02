"""Read/write tests for the CLUPOTRD/CLUPOTWR file grammar."""

from io import StringIO

import pytest

from ..cluster_potentials import ClusterPotential
from ..potentials import PeriodicPotential


def _section(name, *lines):
    return "\n".join(("*" * 79, name, *lines))


def _block(name, typ, *data):
    return "\n".join((_section(name, f"TYPE      {typ}", *data), "=" * 79))


def _sample(*, shifted=False, mesh=False, broken_occupation=False):
    """Small native-writer-style file; IQ and TYPE include host offsets."""
    parts = [
        "*" * 79,
        "HEADER    'SPR-KKR cluster dataset created by CLUSCF'",
        "*" * 79,
        "TITLE     'Fe substitution in Cu'",
        "SYSTEM    'Cu with an isolated Fe impurity'",
        _section("GLOBAL SYSTEM PARAMETER", "NQCLU     1", "NTCLU     1", f"NMCLU     {int(mesh)}"),
        _section(
            "SCF-INFO",
            "INFO      'embedded cluster'",
            "SCFSTATUS ITERATING",
            "FULLPOT   F",
            "BREITINT  F",
            "NONMAG    F",
            "ORBPOL    NONE",
            "EXTFIELD  F",
            "BLCOUPL   F",
            "BEXT      0.0",
            "SEMICORE  F",
            "LLOYD     F",
            "NE        32",
            "IBZINT    2",
            "NKTAB     100",
            "XC-POT    VWN",
            "SCF-ALG   BROYDEN",
            "SCF-ITER  3",
            "SCF-MIX   0.2",
            "SCF-TOL   1e-5",
            "RMSAVV    1e-4",
            "RMSAVB    1e-4",
            "EF        0.4",
            "VMTZ      0.1",
        ),
        _section("LATTICE", "SYSDIM    3D", "SYSTYPE   EMBEDDED-CLUSTER"),
        _section(
            "SITES",
            "positions of cluster sites       (QX,QY,QZ) given only for info include SHIFTS",
            "     IQCLU            N5VEC_IQCLU          IQ       QX        QY        QZ",
            "         1         0   0   0   0   0         1       0.0       0.0       0.0",
        ),
        _section(
            "SHIFTS",
            "shift from original lattice site positions",
            f"SHIFT     {'T' if shifted else 'F'}",
            "     IQCLU        DQX             DQY             DQZ",
            f"         1   {'0.25' if shifted else '0.0'}  0.0  0.0",
        ),
        _section(
            "FORCES",
            "forces acting on the cluster atoms",
            "     IQCLU        FQX             FQY             FQZ",
            "         1   0.0  0.0  0.0",
        ),
        _section(
            "OCCUPATION",
            "     IQCLU    IMQCLU    NOQCLU   ITOQCLU      CONC",
            "         1         7         "
            + ("2" if broken_occupation else "1")
            + "         1   1.00000",
        ),
        _section(
            "MAGNETISATION DIRECTION",
            "        IQ      QMTET      QMPHI",
            "        21       0.0        0.0",
        ),
    ]
    if mesh:
        parts.append(
            _section(
                "MESH INFORMATION",
                "MESH-TYPE EXPONENTIAL",
                " IM     R(1)       DX       JRMT     RMT     JRWS    RWS",
                "  7   0.000001   0.02       2       2.5      3      3.0",
            )
        )
    parts.extend(
        [
            _section(
                "TYPES",
                "ITCLU TXT_TCLU Z_TCLU NCOR_TCLU NVAL_TCLU NSEMCORSHL_TCLU",
                "     1 Fe 26 18 8 0",
            ),
            _block(
                "POTENTIAL",
                9,
                " 1.0E+00  2.0E+00  3.0E+00",
                " 0.0E+00  0.0E+00  0.0E+00",
            ),
            _block(
                "CHARGE",
                9,
                " 1.0E+00  2.0E+00  3.0E+00",
                " 0.0E+00  0.0E+00  0.0E+00",
            ),
            _block("MOMENTS", 9, " 1.0E+00  0.0E+00  2.0E+00  0.0E+00  0.0E+00"),
            _section("CORE STATES"),
        ]
    )
    return "\n".join(parts) + "\n"


@pytest.mark.parametrize("shifted,mesh", [(False, False), (False, True), (True, False), (True, True)])
def test_cluster_potential_round_trip(shifted, mesh):
    cluster = ClusterPotential.from_string(_sample(shifted=shifted, mesh=mesh))
    output = StringIO()
    cluster.save_to_file(output, validate=False)
    native = output.getvalue()
    if not mesh:
        assert "\nMESH INFORMATION\n" not in native
    for cluster in (cluster, ClusterPotential.from_string(native)):
        assert cluster.GLOBAL_SYSTEM_PARAMETER.NQCLU() == 1
        assert cluster.GLOBAL_SYSTEM_PARAMETER.NTCLU() == 1
        assert cluster.SITES.DATA()[0]["IQ"] == 1
        assert cluster.SITES.DATA()[0]["N5VEC1"] == 0
        assert cluster.SHIFTS.SHIFT() is shifted
        assert cluster.SHIFTS.DATA()[0]["DQX"] == pytest.approx(0.25 if shifted else 0.0)
        assert cluster.OCCUPATION.DATA()[0]["NOQCLU"] == 1
        assert cluster.MAGNETISATION_DIRECTION.DATA()[0]["IQ"] == 21
        assert cluster.MAGNETISATION_DIRECTION.DATA()[0]["QMTET"] == 0.0
        assert len(cluster.POTENTIAL) == 1
        assert cluster.POTENTIAL[0].TYPE() == 9
        if mesh:
            assert cluster.MESH_INFORMATION.DATA()[0]["IM"] == 7
            assert cluster.MESH_INFORMATION.DATA()[0]["JRWS"] == 3


def test_invalid_occupation_count_is_rejected():
    with pytest.raises(Exception):
        ClusterPotential.from_string(_sample(broken_occupation=True))


def test_embedded_atoms_to_start_cluster_potential_and_back():
    """START CLUPOT has a second magnetisation header and no radial data."""
    import numpy as np
    from ase import Atoms
    from ...sprkkr.sprkkr_atoms import SPRKKRAtoms
    from ..potentials import Potential
    from ..cluster_potentials import EmbeddedPotential

    host = Potential.from_atoms(Atoms("Cu", positions=[[0., 0., 0.]], cell=[2., 2., 2.], pbc=True))
    atoms = SPRKKRAtoms.from_embedding(host, [(0, (1, 0, 0), "Fe")])
    atoms.sites[0].embedding.displacement = (0.1, 0.0, 0.0)
    assert isinstance(host, PeriodicPotential)
    cluster = Potential.from_atoms(atoms)
    assert isinstance(cluster, ClusterPotential) and isinstance(cluster, EmbeddedPotential)
    assert cluster.host is host and Potential.from_atoms(atoms) is cluster
    assert not cluster.is_scf_converged()

    assert cluster.SCF_INFO.SCFSTATUS() == "START"
    assert cluster.GLOBAL_SYSTEM_PARAMETER.NQCLU() == 1
    assert cluster.SITES.DATA()[0]["N5VEC1"] == 1
    assert cluster.SITES.DATA()[0]["IQ"] == 1
    assert cluster.OCCUPATION.DATA()[0]["NOQCLU"] == 1
    assert len(cluster.POTENTIAL) == 0

    text = StringIO()
    cluster.save_to_file(text, validate=False)
    native = text.getvalue()
    assert "Initial cluster magnetisation directions" in native
    assert "\nFORCES\n" not in native
    restored = ClusterPotential.from_string(native)
    alternative = native.replace("Initial cluster magnetisation directions", "initial directions")
    assert ClusterPotential.from_string(alternative).SCF_INFO.SCFSTATUS() == "START"
    result = restored.to_atoms(host)

    assert result.info["sprkkr_embedding_host"] is host
    assert result.sites[0].embedding.cell_index == (1, 0, 0)
    assert result.sites[0].occupation.as_dict == {"Fe": 1.0}
    np.testing.assert_allclose(result.positions, atoms.positions)
    np.testing.assert_allclose(result.sites[0].embedding.displacement, [0.1, 0, 0])


def _radial_host():
    """Host with eight native types and six radial meshes."""
    import numpy as np
    from ase import Atoms

    host = PeriodicPotential(
        Atoms("Cu20", positions=np.zeros((20, 3)), cell=[2, 2, 2], pbc=True),
        set_from_atoms=False,
    )
    host.LATTICE.ALAT = 4.0
    host.LATTICE.SYSDIM = "3D"
    host.LATTICE.SYSTYPE = "BULK"
    host.TYPES.DATA = [("Cu", 29, 18, 11, 0)] * 8
    host.MESH_INFORMATION.DATA = [(1e-6, 0.02, 2, 2.5, 721, 3.0)] * 6
    host.OCCUPATION.DATA = [(1, 1, 1, [(1, 1.0)])] * 20
    return host



@pytest.mark.parametrize("fullpot", [False, True])
def test_iterating_radial_data_map_to_atomic_type_and_round_trip(fullpot):
    import numpy as np

    host = _radial_host()
    native = _sample(mesh=True)
    if fullpot:
        native = native.replace("FULLPOT   F", "FULLPOT   T")
        native = native.replace(
            "  7   0.000001   0.02       2       2.5      3      3.0",
            "  7   0.000001   0.02       2       2.5      3      3.0\n"
            " IM JRNS1 JRCRI NPAN JRCUT\n"
            "  7   1       2      1   3",
        )
        potential_payload = "NFP\n 1 2\n 3.250E-02 4.000E-01"
        charge_payload = "NFP\n 3 4\n 1.125E-03 2.250E-03"
        for name, payload in (("POTENTIAL", potential_payload), ("CHARGE", charge_payload)):
            radial = (" 1.0E+00  2.0E+00  3.0E+00", " 0.0E+00  0.0E+00  0.0E+00")
            native = native.replace(_block(name, 9, *radial), _block(name, 9, *radial, payload))
    source = ClusterPotential.from_string(native)
    atoms = source.to_atoms(host)
    atom_type = next(iter(atoms.sites[0].occupation.items()))[0]
    assert atom_type.mesh.jrws == 3
    np.testing.assert_allclose(atom_type.potential.raw_value,
                               [[1, 2, 3], [0, 0, 0]])
    np.testing.assert_allclose(atom_type.charge.raw_value,
                               [[1, 2, 3], [0, 0, 0]])
    assert atom_type.moments.as_tuple() == (1, 0, 2, 0, 0)
    if fullpot:
        assert atom_type.potential.fullpot_data.strip() == potential_payload
        assert atom_type.charge.fullpot_data.strip() == charge_payload
        assert tuple(atom_type.mesh.fullpot.jrcut) == (3,)

    from unittest.mock import patch
    with patch.object(ClusterPotential, "from_string", side_effect=AssertionError("unexpected reparse")):
        written = ClusterPotential.from_atoms(atoms)
    assert written.TYPES.DATA()[0]["TXT"] == "Fe"
    assert written.MESH_INFORMATION.DATA()[0]["IM"] == 7
    assert written.MOMENTS[0].TYPE() == 9
    assert written.SCF_INFO.SCFSTATUS() == "ITERATING"
    assert written.GLOBAL_SYSTEM_PARAMETER.NMCLU() == 1
    assert written.POTENTIAL[0].TYPE() == 9
    assert written.OCCUPATION.DATA()[0]["IMQCLU"] == 7
    output = StringIO()
    written.save_to_file(output, validate=False)
    saved = ClusterPotential.from_string(output.getvalue(), host=host)
    assert saved.SCF_INFO.SCFSTATUS() == "ITERATING"
    assert saved.OCCUPATION.DATA()[0]["IMQCLU"] == 7
    assert saved.POTENTIAL[0].TYPE() == saved.MOMENTS[0].TYPE() == 9
    restored = saved.to_atoms()
    restored_type = next(iter(restored.sites[0].occupation.items()))[0]
    np.testing.assert_allclose(restored_type.potential.raw_value,
                               atom_type.potential.raw_value)
    np.testing.assert_allclose(restored_type.charge.raw_value,
                               atom_type.charge.raw_value)
    assert restored_type.moments.as_tuple() == atom_type.moments.as_tuple()
    if fullpot:
        for potential in (written, saved):
            assert potential.SCF_INFO.FULLPOT()
            assert potential.POTENTIAL[0].FULLPOT().strip() == potential_payload
            assert potential.CHARGE[0].FULLPOT().strip() == charge_payload
            assert potential.MESH_INFORMATION.FULLPOT() is not None
        assert restored_type.potential.fullpot_data.strip() == potential_payload
        assert restored_type.charge.fullpot_data.strip() == charge_payload


def test_invalid_global_radial_type_is_rejected():
    host = _radial_host()
    source = _sample(mesh=True).replace("TYPE      9", "TYPE      1")
    cluster = ClusterPotential.from_string(source)
    with pytest.raises(ValueError, match="does not refer to a cluster type"):
        cluster.to_atoms(host)


def test_shared_cluster_type_remains_shared_across_start_round_trip():
    import numpy as np
    from ase import Atoms
    from ...sprkkr.sprkkr_atoms import SPRKKRAtoms

    host = PeriodicPotential(Atoms("Cu2", positions=[[0, 0, 0], [1, 0, 0]],
                    cell=[2, 2, 2], pbc=True))
    atoms = SPRKKRAtoms.from_embedding(
        host, [(0, (0, 0, 0), "Fe"), (1, (0, 0, 0), "Fe")]
    )
    atoms.sites[1].site_type = atoms.sites[0].site_type
    cluster = ClusterPotential.from_atoms(atoms)
    assert cluster.GLOBAL_SYSTEM_PARAMETER.NTCLU() == 1

    restored = cluster.to_atoms(host)
    assert restored.sites[0].site_type is not restored.sites[1].site_type
    first_type = next(iter(restored.sites[0].occupation.items()))[0]
    second_type = next(iter(restored.sites[1].occupation.items()))[0]
    assert first_type is second_type
    written = ClusterPotential.from_atoms(restored)
    assert written.GLOBAL_SYSTEM_PARAMETER.NTCLU() == 1



def test_cluster_potential_rejects_nonperiodic_host_without_replacing_valid_host():
    from types import SimpleNamespace

    host = _radial_host()
    cluster = ClusterPotential.from_string(_sample(mesh=True), host=host)
    original_atoms = cluster.atoms
    assert cluster.host is host
    assert original_atoms.info["sprkkr_embedding_host"] is host
    assert cluster.to_atoms().info["sprkkr_embedding_host"] is host
    imitation = SimpleNamespace(
        atoms=host.atoms, LATTICE=host.LATTICE, OCCUPATION=host.OCCUPATION,
    )
    for invalid_host in (imitation, cluster, host.atoms):
        with pytest.raises(TypeError, match="periodic host Potential"):
            cluster.host = invalid_host
        assert cluster.host is host
        assert cluster.atoms is original_atoms
    with pytest.raises(TypeError, match="periodic host Potential"):
        ClusterPotential.from_string(_sample(mesh=True), host=imitation)
    other = _radial_host()
    cluster.host = other
    assert cluster.host is other
    assert cluster.atoms.info["sprkkr_embedding_host"] is other


def test_cluster_convergence_uses_shared_scf_state():
    cluster = ClusterPotential.from_string(_sample())
    assert not cluster.is_scf_converged()
    cluster.SCF_INFO.SCFSTATUS = "CONVERGED"
    assert cluster.is_scf_converged()
    cluster.SCF_INFO.SCFSTATUS = "START"
    assert not cluster.is_scf_converged()
