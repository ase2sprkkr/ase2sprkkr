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
    source = _sample(shifted=shifted, mesh=mesh).replace("NONMAG    F", "NOMAG     T")
    cluster = ClusterPotential.from_string(source)
    assert cluster.SCF_INFO.NOMAG is cluster.SCF_INFO.NONMAG
    output = StringIO()
    cluster.save_to_file(output, False, validate=False)
    native = output.getvalue()
    assert "NONMAG" in native and "NOMAG" not in native
    if not mesh:
        assert "\nMESH INFORMATION\n" not in native
    cluster = ClusterPotential.from_string(native)
    assert cluster.SCF_INFO.NONMAG() is True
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
    host = Potential.from_atoms(Atoms("Cu", positions=[[0., 0., 0.]], cell=[2., 2., 2.], pbc=True))
    host.atoms.sprkkr_scf.update({"SCF-MIX": 0.35, "SCFSTATUS": "CONVERGED"})
    atoms = SPRKKRAtoms.from_embedding(host, [(0, (1, 0, 0), "Fe")])
    assert atoms.sprkkr_scf["SCF-MIX"] == 0.35
    assert atoms.sprkkr_scf["SCFSTATUS"] == "START"
    host.atoms.sprkkr_scf["SCF-MIX"] = 0.5
    atoms.sites[0].embedding.displacement = (0.1, 0.0, 0.0)
    assert isinstance(Potential(), PeriodicPotential)
    assert isinstance(host, PeriodicPotential)
    atoms.sprkkr_scf["SCFSTATUS"] = "START"
    cluster = Potential.from_atoms(atoms)
    assert cluster.host is host and Potential.from_atoms(atoms) is cluster
    assert cluster.SCF_INFO["SCF-MIX"]() == 0.35
    assert atoms.sprkkr_scf["SCFSTATUS"] == "START"
    assert not cluster.is_scf_converged()

    text = StringIO()
    cluster.save_to_file(text, validate=False)
    native = text.getvalue()
    assert "Initial cluster magnetisation directions" in native
    assert "\nFORCES\n" not in native
    restored = ClusterPotential.from_string(native)
    alternative = native.replace("Initial cluster magnetisation directions", "initial directions")
    assert ClusterPotential.from_string(alternative).SCF_INFO.SCFSTATUS() == "START"
    assert restored.MAGNETISATION_DIRECTION.DESCRIPTION() == "Initial cluster magnetisation directions"
    assert restored.SCF_INFO.SCFSTATUS() == "START"
    assert len(restored.POTENTIAL) == 0
    result = restored.update_atoms(host=host)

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
    # Matching an unrelated host mesh is not enough to omit a cluster mesh.
    host_meshes = host.MESH_INFORMATION.DATA().copy()
    host_meshes[1] = (1e-6, 0.02, 2, 2.5, 3, 3.0)
    host.MESH_INFORMATION.DATA = host_meshes
    native = _sample(mesh=True).replace("ORBPOL    NONE", "ORBPOL    BROOKS")
    native = native.replace(_section("CORE STATES"), _block("CORE STATES", 9,
                            "NCORE 2", "L ECORE", "0 -5.0D+02", "1 -3.1E+00",
                            "0 -4.9E+02", "1 -3.0E+00"))
    native = native.replace(_section("CORE STATES"), _block("VECTOR-POTENTIAL", 9,
                            "LOPT      2", " 1.0 2.0 3.0", " 4.0 5.0 6.0")
                            + "\n" + _section("CORE STATES"))
    native = native.replace("FQZ\n         1   0.0  0.0  0.0",
                            "FQZ\n         1   0.2  0.0  0.0")
    if fullpot:
        # A FULLPOT host mesh with matching data is reused by CLUPOT.
        host.MESH_INFORMATION.DATA = [(1e-6, 0.02, 2, 2.5, 3, 3.0)] * 6
        host.MESH_INFORMATION.FULLPOT = [(2, 3, 1, [3])] * 6
        native = native.replace("FULLPOT   F", "FULLPOT   T")
        native = native.replace(
            "  7   0.000001   0.02       2       2.5      3      3.0",
            "  7   0.000001   0.02       2       2.5      3      3.0\n"
            " IM JRNS1 JRCRI NPAN JRCUT\n"
            "  7   2       3      1   3",
        )
        potential_payload = "NFP 2\nNLMFPT 4\nLM 3\n 0.0325 0.4\n 0.1 0.2"
        charge_payload = "-" * 79 + "\nNFP 2\nNLMFPT 4\nLM 1\n 1 2 3\n 4 5 6\nLM 3\n 7 8 9\n 10 11 12"
        for name, payload in (("POTENTIAL", potential_payload), ("CHARGE", charge_payload)):
            radial = (" 1.0E+00  2.0E+00  3.0E+00", " 0.0E+00  0.0E+00  0.0E+00")
            native = native.replace(_block(name, 9, *radial), _block(name, 9, *radial, payload))
    source = ClusterPotential.from_string(native)
    atoms = source.update_atoms(host=host)
    atom_type = next(iter(atoms.sites[0].occupation.items()))[0]
    assert atom_type.mesh.jrws == 3
    np.testing.assert_allclose(atom_type.potential.raw_value,
                               [[1, 2, 3], [0, 0, 0]])
    np.testing.assert_allclose(atom_type.charge.raw_value,
                               [[1, 2, 3], [0, 0, 0]])
    assert atom_type.moments.as_tuple() == (1, 0, 2, 0, 0)
    assert atom_type.lopt == 2
    assert atom_type.core_states == ((0, (-500.0, -490.0)), (1, (-3.1, -3.0)))
    np.testing.assert_array_equal(atom_type.vector_potential.raw_value, [[1, 2, 3], [4, 5, 6]])
    np.testing.assert_allclose(atoms.arrays["sprkkr_forces"], [[0.2, 0., 0.]])
    if fullpot:
        assert atom_type.nlmfpt == 4
        np.testing.assert_array_equal(atom_type.potential.fullpot[3], [[0.0325, 0.4], [0.1, 0.2]])
        np.testing.assert_array_equal(atom_type.charge.fullpot[1], [[1, 2, 3], [4, 5, 6]])
        np.testing.assert_array_equal(atom_type.charge.fullpot[3], [[7, 8, 9], [10, 11, 12]])
        assert tuple(atom_type.mesh.fullpot.jrcut) == (3,)

    from unittest.mock import patch
    atoms.sprkkr_scf["SCFSTATUS"] = "CONVERGED"
    atom_type.core_states = ((0, (-499.0, -490.0)), (1, (-3.1, -3.0)))
    with patch.object(ClusterPotential, "from_string", side_effect=AssertionError("unexpected reparse")):
        written = ClusterPotential.from_atoms(atoms)
    output = StringIO()
    written.save_to_file(output, validate=False)
    assert len(written.POTENTIAL) == len(written.CHARGE) == len(written.MOMENTS) == 1
    assert len(written["VECTOR-POTENTIAL"]) == 1
    saved = ClusterPotential.from_string(output.getvalue(), host=host)
    assert saved.SCF_INFO.SCFSTATUS() == "CONVERGED"
    assert saved.TYPES.DATA()[0]["TXT"] == "Fe"
    assert saved.GLOBAL_SYSTEM_PARAMETER.NMCLU() == (0 if fullpot else 1)
    assert saved.OCCUPATION.DATA()[0]["IMQCLU"] == (1 if fullpot else 7)
    if fullpot:
        assert saved.MESH_INFORMATION.DATA() is None
    else:
        assert saved.MESH_INFORMATION.DATA()[0]["IM"] == 7
    assert saved.POTENTIAL[0].TYPE() == saved.MOMENTS[0].TYPE() == 9
    restored = saved.update_atoms()
    restored_type = next(iter(restored.sites[0].occupation.items()))[0]
    np.testing.assert_allclose(restored_type.potential.raw_value,
                               atom_type.potential.raw_value)
    np.testing.assert_allclose(restored_type.charge.raw_value,
                               atom_type.charge.raw_value)
    assert restored_type.moments.as_tuple() == atom_type.moments.as_tuple()
    assert restored_type.lopt == atom_type.lopt
    assert restored_type.core_states == atom_type.core_states
    assert saved["CORE STATES"][0].TYPE() == 9
    assert saved["CORE STATES"][0].NCORE() == 2
    np.testing.assert_array_equal(restored_type.vector_potential.raw_value, atom_type.vector_potential.raw_value)
    np.testing.assert_array_equal(restored.arrays["sprkkr_forces"], atoms.arrays["sprkkr_forces"])
    if fullpot:
        assert saved.SCF_INFO.FULLPOT()
        assert saved.POTENTIAL[0].FULLPOT.NFP() == saved.CHARGE[0].FULLPOT.NFP() == 2
        assert saved.POTENTIAL[0].FULLPOT.NLMFPT() == 4
        assert saved.MESH_INFORMATION.FULLPOT() is None
        assert tuple(restored_type.mesh.fullpot.jrcut) == (3,)
        assert restored_type.nlmfpt == 4
        for original_radial, restored_radial in ((atom_type.potential, restored_type.potential),
                                                  (atom_type.charge, restored_type.charge)):
            assert original_radial.fullpot.keys() == restored_radial.fullpot.keys()
            for lm, data in original_radial.fullpot.items():
                np.testing.assert_array_equal(restored_radial.fullpot[lm], data)

        # Native FULLPOT may have JRWS=0 and thus two empty spherical
        # charge records. CLUPOTWR can also use the previous IRTOP for
        # nonspherical charge data. Preserve what is actually in the file.
        host_data = host.MESH_INFORMATION.DATA().copy()
        host_data["JRWS"] = 0
        host.MESH_INFORMATION.DATA = host_data
        atom_type.mesh.jrws = 0
        atom_type.charge = np.empty((2, 0))
        atom_type.charge.fullpot = {1: np.arange(8.).reshape(2, 4),
                                   3: np.arange(6.).reshape(2, 3)}
        # Brooks uses JRWS, not JRCRI.
        atom_type.vector_potential = np.empty((2, 0))
        output = StringIO()
        written.save_to_file(output, validate=False)
        again = ClusterPotential.from_string(output.getvalue(), host=host)
        actual = again.atoms.sites[0].atomic_type(0)
        assert actual.mesh.jrws == 0 and len(actual.mesh) == 3
        assert actual.charge.raw_value.shape == (2, 0)
        np.testing.assert_array_equal(actual.charge.fullpot[1], atom_type.charge.fullpot[1])
        np.testing.assert_array_equal(actual.charge.fullpot[3], atom_type.charge.fullpot[3])


def test_core_states_counts_and_explicit_empty_block():
    host = _radial_host()
    base = _sample(mesh=True)
    empty = ClusterPotential.from_string(base)
    assert len(empty["CORE STATES"]) == 0
    assert empty.update_atoms(host=host).sites[0].atomic_type(0).core_states is None

    text = base.replace(_section("CORE STATES"), _block("CORE STATES", 9, "NCORE 0"))
    cluster = ClusterPotential.from_string(text)
    assert cluster.update_atoms(host=host).sites[0].atomic_type(0).core_states == ()
    output = StringIO()
    cluster.save_to_file(output, False, validate=False)
    assert ClusterPotential.from_string(output.getvalue()).update_atoms(host=host).sites[0].atomic_type(0).core_states == ()

    for lines, message in (
        (("NCORE 2", "L ECORE", "0 -5.0"), "NCORE"),
        (("NCORE 1", "L ECORE", "0 -5.0", "1 -4.0"), "Inconsistent L"),
    ):
        source = base.replace(_section("CORE STATES"), _block("CORE STATES", 9, *lines))
        with pytest.raises(ValueError, match=message):
            ClusterPotential.from_string(source).update_atoms(host=host)

    duplicate = text + "TYPE      9\nNCORE 0\n" + "=" * 79 + "\n"
    with pytest.raises(ValueError, match="Duplicate CORE STATES TYPE"):
        ClusterPotential.from_string(duplicate).update_atoms(host=host)


def test_cluster_host_validation_preserves_existing_host():
    host = _radial_host()
    saved = ClusterPotential.from_string(_sample(mesh=True), host=host)
    from types import SimpleNamespace
    original_atoms = saved.atoms
    assert saved.host is host
    assert original_atoms.info["sprkkr_embedding_host"] is host
    assert saved.update_atoms().info["sprkkr_embedding_host"] is host
    imitation = SimpleNamespace(
        atoms=host.atoms, LATTICE=host.LATTICE, OCCUPATION=host.OCCUPATION,
    )
    for invalid_host in (imitation, saved, host.atoms):
        with pytest.raises(TypeError, match="periodic host Potential"):
            saved.host = invalid_host
        assert saved.host is host
        assert saved.atoms is original_atoms
    with pytest.raises(TypeError, match="periodic host Potential"):
        ClusterPotential.from_string(_sample(mesh=True), host=imitation)
    other = _radial_host()
    saved.host = other
    assert saved.host is other
    assert saved.atoms.info["sprkkr_embedding_host"] is other



@pytest.mark.parametrize("section", ["POTENTIAL", "CORE STATES"])
def test_invalid_global_radial_type_is_rejected(section):
    host = _radial_host()
    source = _sample(mesh=True)
    if section == "CORE STATES":
        source = source.replace(_section("CORE STATES"), _block("CORE STATES", 1, "NCORE 0"))
    else:
        source = source.replace("TYPE      9", "TYPE      1", 1)
    cluster = ClusterPotential.from_string(source)
    with pytest.raises(ValueError, match=f"{section} TYPE 1 does not refer"):
        cluster.update_atoms(host=host)


def test_shared_cluster_type_remains_shared_across_start_round_trip():
    from ase import Atoms
    from ...sprkkr.sprkkr_atoms import SPRKKRAtoms

    host = PeriodicPotential(Atoms("Cu2", positions=[[0, 0, 0], [1, 0, 0]],
                    cell=[2, 2, 2], pbc=True))
    atoms = SPRKKRAtoms.from_embedding(
        host, [(0, (0, 0, 0), "Fe"), (1, (0, 0, 0), "Fe"), (0, (1, 0, 0), "Fe")]
    )
    atoms.sites[1].site_type = atoms.sites[0].site_type
    cluster = ClusterPotential.from_atoms(atoms)
    assert cluster.GLOBAL_SYSTEM_PARAMETER.NTCLU() == 2
    assert [row["ITCLU CONC"][0][0] for row in cluster.OCCUPATION.DATA()] == [1, 1, 2]

    restored = cluster.update_atoms(host=host)
    assert restored.sites[0].site_type is not restored.sites[1].site_type
    first_type = next(iter(restored.sites[0].occupation.items()))[0]
    second_type = next(iter(restored.sites[1].occupation.items()))[0]
    assert first_type is second_type
    assert first_type is not next(iter(restored.sites[2].occupation.items()))[0]
    written = ClusterPotential.from_atoms(restored)
    assert written.GLOBAL_SYSTEM_PARAMETER.NTCLU() == 2
