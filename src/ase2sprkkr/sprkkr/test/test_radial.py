from types import SimpleNamespace

import numpy as np
import pytest

from ase2sprkkr.sprkkr.radial import RadialPotential


def test_julich_representation_round_trip():
    mesh = SimpleNamespace(coors=np.asarray([0.5, 1.0, 2.0, 4.0]))
    z = 3.0
    munchen = np.asarray(
        [
            [10, 11, 12, 13],
            [1, 2, 3, 4],
        ]
    )

    potential = RadialPotential.from_munchen(munchen.copy(), mesh, z)
    zr = z / mesh.coors
    expected_up = munchen[0] + munchen[1] + 2 * zr
    expected_down = munchen[0] - munchen[1] + 2 * zr

    np.testing.assert_allclose(potential.zr, zr)
    np.testing.assert_allclose(potential.up, expected_up)
    np.testing.assert_allclose(potential.down, expected_down)
    np.testing.assert_allclose(
        potential.julich,
        np.asarray([expected_up, expected_down]),
    )

    reconstructed = RadialPotential.from_julich(potential.julich, mesh, z)
    np.testing.assert_allclose(reconstructed.munchen, munchen)
    integer_julich = np.asarray([[11, 12, 13, 14], [4, 5, 6, 7]])
    converted = RadialPotential.from_julich(integer_julich, mesh, z)
    np.testing.assert_allclose(converted.munchen, [
        (integer_julich[0] + integer_julich[1]) / 2 - 2 * zr,
        [3.5] * 4,
    ])
    assert np.issubdtype(converted.munchen.dtype, np.floating)
    np.testing.assert_allclose(converted.julich, integer_julich)
    potential.z = 4.
    np.testing.assert_allclose(potential.zr, 4. / mesh.coors)


@pytest.mark.parametrize("shallow", [False, True])
def test_fullpot_payload_survives_equivalent_mesh_copy_and_refuses_remesh(shallow):
    from ase2sprkkr.sprkkr.radial import RadialCharge
    from ase2sprkkr.sprkkr.radial_meshes import ExponentialMesh

    mesh = ExponentialMesh(1e-6, 0.02, 2, 1.0, 3, 1.5)
    mesh.set_fullpot((1, 2, 1, [3]))
    payload = {3: np.ones((2, 3))}
    radial_potential = RadialPotential(np.ones((2, 3)), mesh, 26, fullpot=payload)
    radial_charge = RadialCharge(np.ones((2, 3)), mesh, fullpot=payload)
    for radial in (radial_potential, radial_charge):
        clone = mesh.copy()
        clone.set_fullpot((1, 2, 1, [3]))
        copied = radial.copy(clone, shallow=shallow)
        np.testing.assert_array_equal(copied.fullpot[3], payload[3])
        assert np.shares_memory(copied.fullpot[3], payload[3]) == shallow
        assert copied.mesh is clone
        np.testing.assert_array_equal(copied.raw_value, radial.raw_value)
        assert np.shares_memory(copied.raw_value, radial.raw_value) == shallow

        different = ExponentialMesh(1e-6, 0.03, 2, 1.0, 3, 1.5)
        different.set_fullpot((1, 2, 1, [3]))
        with pytest.raises(ValueError, match="cannot be remeshed"):
            radial.copy(different, shallow=shallow)
        assert radial.mesh is mesh
        assert radial.fullpot is payload


@pytest.mark.parametrize("shallow", [False, True])
def test_atomic_type_radial_fields_share_mesh_and_copy_policy(shallow):
    from ase2sprkkr.sprkkr.atomic_types import AtomicType
    from ase2sprkkr.sprkkr.radial_meshes import ExponentialMesh

    mesh = ExponentialMesh(1e-6, 0.02, 2, 1.0, 4, 1.5)
    atomic_type = AtomicType("Fe_3", mesh=mesh)
    atomic_type.potential = np.ones((2, 4))
    atomic_type.charge = np.ones((2, 4))
    atomic_type.vector_potential = np.arange(8.).reshape(2, 4)
    atomic_type.breit_potential = np.arange(24.).reshape(3, 2, 4)
    atomic_type.lopt = 2
    assert atomic_type.symbol == "Fe" and atomic_type.to_tuple()[0] == "Fe_3"

    target = mesh.copy()
    clone = atomic_type.copy(target, shallow=shallow)
    assert clone.lopt == 2 and clone.label == "Fe_3"
    for name in ("potential", "charge", "vector_potential", "breit_potential"):
        source, copied = getattr(atomic_type, name), getattr(clone, name)
        assert copied.mesh is target
        assert np.shares_memory(source.raw_value, copied.raw_value) == shallow
        np.testing.assert_allclose(copied(target.coors), source.raw_value)

    target = ExponentialMesh(1e-6, 0.015, 2, 1.0, 5, 1.5)
    expected = clone.breit_potential(target.coors)
    clone.mesh = target
    assert clone.breit_potential.mesh is target
    np.testing.assert_allclose(clone.breit_potential(target.coors), expected)
    clone.reset()
    assert all(getattr(clone, name) is None for name in
               ("potential", "charge", "vector_potential", "breit_potential", "lopt"))
    assert atomic_type.breit_potential is not None
