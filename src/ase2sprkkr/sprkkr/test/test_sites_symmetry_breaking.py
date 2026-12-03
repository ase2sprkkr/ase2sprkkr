"""All Site mutation interfaces reject shared types until explicitly detached."""

from operator import setitem, delitem

import numpy as np
import pytest

from ..moments import Moments
from ..radial import RadialPotential
from ..radial_meshes import ExponentialMesh
from ..reference_systems import ReferenceSystem
from ..sprkkr_atoms import SPRKKRAtoms


@pytest.fixture(scope="module")
def pristine_atoms():
    atoms = SPRKKRAtoms("NaCl")
    _ = atoms.sites
    return atoms


@pytest.fixture
def shared_sites(pristine_atoms):
    atoms = pristine_atoms.copy()
    first, second = atoms.sites
    second.site_type = first.site_type
    return first, second


def check_detached_mutation(first, second, mutate, observe):
    before = observe(second)
    with pytest.raises(RuntimeError, match="break_symmetry"):
        mutate(first)
    np.testing.assert_equal(observe(first), before)
    first.break_symmetry()
    mutate(first)
    np.testing.assert_equal(observe(second), before)
    assert first.site_type is not second.site_type


@pytest.mark.parametrize("operation", [
    "setter", "setitem", "add", "set", "delitem", "clean", "replace_type",
])
def test_occupation_mutation_requires_detachment(shared_sites, operation):
    first, second = shared_sites
    initial = {"Na": 1.0}
    if operation in ("setitem", "delitem", "clean"):
        initial = {"Na": 0.6, "Fe": 0.4} if operation != "clean" else {"Na": 1.0, "Fe": 0.0}
        first.site_type.occupation.set(initial)
    mutations = {
        "setter": lambda site: setattr(site, "occupation", {"Fe": 1.0}),
        "setitem": lambda site: setitem(site.occupation, "Na", 0.7),
        "add": lambda site: site.occupation.add("Fe", 0.3),
        "set": lambda site: site.occupation.set({"Fe": 0.6, "Ni": 0.4}),
        "delitem": lambda site: delitem(site.occupation, "Fe"),
        "clean": lambda site: site.occupation.clean(),
        "replace_type": lambda site: site.occupation.replace_type("Na", "Fe"),
    }
    check_detached_mutation(first, second, mutations[operation], lambda site: site.occupation.to_dict(True))
    assert first.occupation.to_dict(True) != initial
    assert sum(first.occupation.to_dict(True).values()) == pytest.approx(1.0)


@pytest.mark.parametrize("operation", ["setter", "remesh", "inplace"])
def test_mesh_mutation_requires_detachment(shared_sites, operation):
    first, second = shared_sites
    original = first.site_type.mesh
    r1 = original.r1
    mesh = ExponentialMesh(r1 * 2, 0.005, None, None, 200, None)
    mutations = {
        "setter": lambda site: setattr(site, "mesh", mesh),
        "remesh": lambda site: site.remesh(mesh),
        "inplace": lambda site: setattr(site.mesh, "r1", r1 * 2),
    }
    check_detached_mutation(first, second, mutations[operation], lambda site: site.mesh.r1)
    assert first.mesh.r1 == pytest.approx(r1 * 2)
    assert second.site_type.mesh is original
    if operation != "inplace":
        assert first.site_type.mesh is mesh


@pytest.mark.parametrize("inplace", (False, True))
def test_potential_mutation_requires_detachment(shared_sites, inplace):
    first, second = shared_sites
    mesh = ExponentialMesh(1.0, 0.005, None, None, 200, None)

    def potential(factor):
        return RadialPotential(np.array([mesh.coors, mesh.coors * 0.5]) * factor, mesh, 11)

    first.break_symmetry()
    first.potential = potential(1.0)
    second.site_type = first.site_type
    original_bt = first.potential.bt.copy()
    mutate = (lambda site: setattr(site.potential, "bt", original_bt * 2)) if inplace else (
        lambda site: setattr(site, "potential", potential(2.0)))
    check_detached_mutation(first, second, mutate, lambda site: site.potential.bt.copy())
    if inplace:
        np.testing.assert_allclose(first.potential.bt, original_bt * 2)
    else:
        assert first.potential(1.0)[0] == pytest.approx(2.0)
        assert second.potential(1.0)[0] == pytest.approx(1.0)


@pytest.mark.parametrize("attribute", ["moments", "reference_system"])
@pytest.mark.parametrize("inplace", (False, True))
def test_other_site_mutations_require_detachment(shared_sites, attribute, inplace):
    first, second = shared_sites
    if attribute == "moments":
        first.break_symmetry()
        first.moments = Moments(1., 2., 3., 4., 5.)
        second.site_type = first.site_type
        observe = lambda site: site.moments.smt
        expected = 9.
        mutate = (lambda site: setattr(site.moments, "smt", expected)) if inplace else (
            lambda site: setattr(site, "moments", Moments(*[expected] * 5)))
    else:
        observe = lambda site: site.reference_system.vref
        expected = observe(first) + 1.
        mutate = (lambda site: setattr(site.reference_system, "vref", expected)) if inplace else (
            lambda site: setattr(site, "reference_system", ReferenceSystem(expected, 0.)))
    check_detached_mutation(first, second, mutate, observe)
    assert observe(first) == pytest.approx(expected)
