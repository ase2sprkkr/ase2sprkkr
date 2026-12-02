"""Tests for the symmetry-guard behaviour of Site proxies.

When a Site's SiteType is shared with other symmetry-equivalent sites,
any attempt to mutate a property through a proxy (or via a direct Site
setter) must raise a RuntimeError that directs the user to call
``site.break_symmetry()`` first.

After calling ``break_symmetry()`` the mutation must succeed and must
only affect the individual site — the other sites keep the original
shared SiteType.
"""

from operator import delitem, setitem

import numpy as np
import pytest

from ..moments import Moments
from ..radial import RadialPotential
from ..radial_meshes import ExponentialMesh
from ..sprkkr_atoms import SPRKKRAtoms
from ..reference_systems import ReferenceSystem


@pytest.fixture(scope="module")
def pristine_atoms():
    """Initialize the identical NaCl site state once per module."""
    atoms = SPRKKRAtoms("NaCl")
    _ = atoms.sites
    return atoms


@pytest.fixture
def shared_sites(pristine_atoms):
    """Copy the pristine state before each independent mutation scenario."""
    atoms = pristine_atoms.copy()
    site0, site1 = atoms.sites[0], atoms.sites[1]
    assert site0.site_type is not pristine_atoms.sites[0].site_type
    site1.site_type = site0.site_type
    assert site0.site_type is site1.site_type
    return atoms, site0, site1


def test_remesh_rejects_shared_site_then_changes_only_detached_site(shared_sites):
    _, site0, site1 = shared_sites
    original = site0.site_type.mesh
    mesh = ExponentialMesh(0.9, 0.005, None, None, 200, None)
    with pytest.raises(RuntimeError, match="break_symmetry"):
        site0.remesh(mesh)
    assert site0.site_type.mesh is site1.site_type.mesh is original
    site0.break_symmetry()
    site0.remesh(mesh)
    assert site0.site_type.mesh is mesh
    assert site1.site_type.mesh is original


@pytest.mark.parametrize("operation,initial,expected", [
    (lambda s: setattr(s, "occupation", {"Fe": 1.0}), {"Na": 1.0}, {"Fe": 1.0}),
    (lambda s: setitem(s.occupation, "Na", .7), {"Na": .6, "Fe": .4}, {"Na": .7, "Fe": .3}),
    (lambda s: s.occupation.add("Fe", .3), {"Na": 1.0}, {"Na": .7, "Fe": .3}),
    (lambda s: s.occupation.set({"Fe": .6, "Ni": .4}), {"Na": 1.0}, {"Fe": .6, "Ni": .4}),
    (lambda s: delitem(s.occupation, "Fe"), {"Na": .6, "Fe": .4}, {"Na": 1.0}),
    (lambda s: s.occupation.clean(), {"Na": 1.0, "Fe": 0.0}, {"Na": 1.0}),
    (lambda s: s.occupation.replace_type("Na", "Fe"), {"Na": 1.0}, {"Fe": 1.0}),
], ids=["setter", "setitem", "add", "set", "delete", "clean", "replace"])
def test_occupation_mutation_requires_detachment(shared_sites, operation, initial, expected):
    _, site0, site1 = shared_sites
    site0.break_symmetry()
    site0.occupation.set(initial)
    site1.site_type = site0.site_type

    def occupation(site):
        assert len(list(site.occupation)) == len(site.occupation)
        return site.occupation.as_dict

    assert occupation(site0) == pytest.approx(initial)
    with pytest.raises(RuntimeError, match="break_symmetry"):
        operation(site0)
    assert occupation(site0) == occupation(site1) == pytest.approx(initial)
    site0.break_symmetry()
    operation(site0)
    assert occupation(site0) == pytest.approx(expected)
    assert occupation(site1) == pytest.approx(initial)


def _potential(mesh, factor):
    return RadialPotential(np.array([mesh.coors, mesh.coors * .5]) * factor, mesh, 11)


@pytest.mark.parametrize("attribute,field,initial,replacement", [
    ("mesh", "r1", lambda: ExponentialMesh(1.0, .005, None, None, 200, None),
     lambda: ExponentialMesh(.5, .005, None, None, 200, None)),
    ("potential", "bt", lambda: _potential(ExponentialMesh(1., .005, None, None, 200, None), 1.),
     lambda: _potential(ExponentialMesh(1., .005, None, None, 200, None), 2.)),
    ("moments", "smt", lambda: Moments(1., 2., 3., 4., 5.),
     lambda: Moments(9., 9., 9., 9., 9.)),
    ("reference_system", "vref", lambda: ReferenceSystem(0., 0.),
     lambda: ReferenceSystem(1., 0.)),
], ids=["mesh", "potential", "moments", "reference"])
@pytest.mark.parametrize("inplace", [False, True])
def test_site_property_mutation_requires_detachment(shared_sites, attribute, field, initial, replacement, inplace):
    _, site0, site1 = shared_sites
    site0.break_symmetry()
    if attribute == "potential":
        site0.mesh = ExponentialMesh(1., .005, None, None, 200, None)
        old_value, new = _potential(site0.site_type.mesh, 1.), _potential(site0.site_type.mesh, 2.)
    else:
        old_value, new = initial(), replacement()
    setattr(site0, attribute, old_value)
    site1.site_type = site0.site_type
    before = np.array(getattr(getattr(site0, attribute), field), copy=True)
    expected = getattr(new, field)

    def mutate():
        if inplace:
            setattr(getattr(site0, attribute), field, expected)
        else:
            setattr(site0, attribute, new)

    with pytest.raises(RuntimeError, match="break_symmetry"):
        mutate()
    np.testing.assert_array_equal(getattr(getattr(site0, attribute), field), before)
    site0.break_symmetry()
    mutate()
    np.testing.assert_allclose(getattr(getattr(site0, attribute), field), expected)
    np.testing.assert_array_equal(getattr(getattr(site1, attribute), field), before)
    if not inplace and attribute == "mesh":
        assert site0.site_type.mesh is new
