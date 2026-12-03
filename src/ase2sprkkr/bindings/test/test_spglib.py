"""Single spglib entry point and original-basis geometry idealization."""

from types import SimpleNamespace

import numpy as np
import pytest
from ase.build import bulk

from ..spglib import (
    TransformedCell, idealize_cell, primitive_site_groups,
    symmetry_dataset, transform_cell,
)
from ...sprkkr.site_equivalence import site_equivalence_tags
from ...sprkkr.sprkkr_atoms import SPRKKRAtoms
from ...sprkkr.atoms_region import AtomsRegion


def test_site_tags_respect_initialized_types_regions_and_partial_sites():
    atoms = SPRKKRAtoms(bulk("Fe", "bcc", a=2.87, cubic=True), symmetry=False)
    _ = atoms.sites
    strict = site_equivalence_tags(atoms)
    relaxed = site_equivalence_tags(atoms, equivalence="occupation")
    assert strict[0] != strict[1]
    assert relaxed[0] == relaxed[1]
    region = AtomsRegion("bulk", slice(None), atoms.cell.array, [True, True, True], atoms=atoms)
    assert len(site_equivalence_tags(region)) == len(atoms)
    sites = atoms.sites.copy()
    sites[1] = 0
    atoms.set_array("sprkkr_sites_data", sites)
    tags = site_equivalence_tags(atoms)
    assert len(tags) == len(atoms)
    assert symmetry_dataset(atoms.cell, atoms.get_scaled_positions(), tags)


def test_idealize_tetragonal_metric_preserves_distinct_c():
    rotations = [
        np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]], dtype=float),
        np.array([[-1, 0, 0], [0, -1, 0], [0, 0, 1]], dtype=float),
        np.array([[0, 1, 0], [-1, 0, 0], [0, 0, 1]], dtype=float),
        np.eye(3),
    ]
    dataset = SimpleNamespace(
        rotations=rotations, translations=np.zeros((4, 3))
    )
    lattice = np.diag([4.0, 4.002, 6.0])
    result, changed = idealize_cell(
        lattice, [[0, 0, 0]], [1], dataset, symprec=0.01
    )
    lengths = np.linalg.norm(result.cell, axis=1)
    assert changed
    assert lengths[0] == pytest.approx(lengths[1], abs=1e-10)
    assert lengths[2] == pytest.approx(6.0, abs=1e-10)
    assert lengths[0] == pytest.approx(np.sqrt((4.0**2+4.002**2)/2))
    np.testing.assert_allclose(result.scaled_positions, [[0, 0, 0]])


def test_idealization_preserves_existing_metric_and_origin():
    dataset = SimpleNamespace(
        rotations=[np.eye(3)], translations=[np.zeros(3)]
    )
    cell = np.array([[2.0, 0.3, 0], [0.2, 3.0, 0], [0.1, 0.2, 4.0]])
    positions = np.array([[0.37, 0.28, 0.19]])
    transformed, changed = idealize_cell(cell, positions, [1], dataset)
    np.testing.assert_array_equal(transformed.cell, cell)
    np.testing.assert_allclose(transformed.scaled_positions, positions)
    assert not changed


def test_operation_permutations_shared_with_spacegroup_info():
    from ..spglib import symmetry_site_permutations

    atoms = SPRKKRAtoms(bulk("Fe", "bcc", a=2.87, cubic=True), symmetry=True)
    info = atoms.spacegroup_info
    table = info.kto_kyda_table()
    tags = site_equivalence_tags(atoms)
    expected = symmetry_site_permutations(
        atoms.cell, atoms.get_scaled_positions(),
        tags, info.dataset.rotations, info.dataset.translations,
    )
    np.testing.assert_array_equal(table, expected)


def test_primitive_site_groups_distinguish_same_species():
    # One species tag, two different primitive sites, each repeated by
    # translation. Output order is deliberately reversed.
    cell = np.diag([2.0, 2.0, 2.0])
    positions = np.array([
        [0., 0., 0.], [.5, 0., 0.],
        [.25, .25, .25], [.75, .25, .25],
    ])
    dataset = SimpleNamespace(
        mapping_to_primitive=np.array([0, 0, 1, 1]),
        primitive_lattice=np.diag([1., 2., 2.]),
        transformation_matrix=np.eye(3),
        origin_shift=np.zeros(3),
    )
    transformed = TransformedCell(
        np.diag([1., 2., 2.]),
        np.array([[.5, .25, .25], [0., 0., 0.]]),
        np.array([1, 1]),
    )
    assert primitive_site_groups(
        cell, positions, [1, 1, 1, 1], dataset, transformed,
    ) == [[2, 3], [0, 1]]


@pytest.mark.parametrize("equivalence", ["site-types", "occupation"])
def test_ase_kinds_resolve_composition_without_splitting_equal_sites(equivalence):
    atoms = bulk("Fe", "bcc", a=2.87, cubic=True)
    atoms.set_array("spacegroup_kinds", np.array([0, 1]))
    atoms.info["occupancy"] = {"0": {"Fe": 1.0}, "1": {"Fe": 1.0}}
    tags = site_equivalence_tags(atoms, equivalence=equivalence)
    assert tags[0] == tags[1]
    assert symmetry_dataset(atoms.cell, atoms.get_scaled_positions(), tags).number == 229

    atoms.info["occupancy"]["1"] = {"Fe": 0.5, "Ni": 0.5}
    tags = site_equivalence_tags(atoms, equivalence=equivalence)
    assert tags[0] != tags[1]


@pytest.mark.parametrize("basis_change", (False, True))
def test_primitive_correspondence_retains_origin(basis_change):
    cell = np.diag([2., 3., 4.])
    positions = np.array([[.13, .21, .27], [.43, .51, .17]])
    basis = np.array([[0., 1., 0.], [1., 0., 0.], [0., 0., 1.]]) if basis_change else np.eye(3)
    transformed = TransformedCell(
        np.linalg.solve(basis.T, cell), (positions[::-1] @ basis.T) % 1., np.array([1, 1]),
    )
    dataset = SimpleNamespace(
        mapping_to_primitive=np.array([0, 1]), primitive_lattice=cell,
        transformation_matrix=basis, origin_shift=np.array([.25, .125, 0.]),
    )
    assert primitive_site_groups(cell, positions, [1, 1], dataset, transformed) == [[1], [0]]


def test_idealization_symmetrizes_inversion_related_positions():
    cell = np.eye(3) * 4.
    positions = np.array([[.201, .3, .3], [.800, .7, .7]])
    data = SimpleNamespace(
        rotations=np.array([np.eye(3), -np.eye(3)]),
        translations=np.zeros((2, 3)),
    )
    result, changed = idealize_cell(
        cell, positions, [1, 1], data, symprec=.01
    )
    assert changed
    np.testing.assert_allclose(
        (result.scaled_positions[0] + result.scaled_positions[1]) % 1.,
        [0., 0., 0.], atol=1e-12,
    )
    np.testing.assert_allclose(result.cell, cell)


@pytest.mark.parametrize("partition", ("shared", "region", "site_type"))
def test_assigned_sites_are_partitioned_by_site_type_and_region(partition):
    atoms = SPRKKRAtoms(bulk("Fe", "bcc", a=2.87, cubic=True), symmetry=partition != "site_type")
    sites = atoms.sites
    assert sites[0] is not sites[1]
    assert (sites[0].site_type is sites[1].site_type) == (partition != "site_type")
    kwargs = {"region_memberships": [("regionA",), ("regionB",)]} if partition == "region" else {}
    if partition == "site_type":
        kwargs["atomic_kinds"] = [7, 7]
    tags = site_equivalence_tags(atoms, assigned_sites=sites, **kwargs)
    assert bool(tags[0] != tags[1]) == (partition != "shared")


@pytest.mark.parametrize(("material", "kinds", "expected"), [
    ("NaCl", None, [0, 1]), ("NaCl", [4, 4], [0, 0]),
    ("NaNa", None, [0, 0]), ("NaNa", [4, 7], [0, 1]),
])
def test_explicit_kinds_override_automatic_species_partition(material, kinds, expected):
    from ...common.unique_values import UniqueValuesMapping
    atoms = bulk(material, "rocksalt", a=5.64)
    tags = site_equivalence_tags(atoms, atomic_kinds=kinds)
    dataset = symmetry_dataset(atoms.cell, atoms.get_scaled_positions(), tags)
    assert UniqueValuesMapping(dataset.equivalent_atoms).is_equivalent_to(expected)
    if material == "NaCl" and kinds is None:
        assert dataset.number == 225
        transformed = transform_cell(atoms.cell, atoms.get_scaled_positions(), tags, to_primitive=True)
        assert len(transformed.tags) == 2 and set(transformed.tags) == set(tags)


@pytest.mark.parametrize("legacy", (False, True))
def test_symmetry_dataset_normalizes_only_legacy_dicts(monkeypatch, legacy):
    import spglib

    fields = {
        "number": 229,
        "equivalent_atoms": np.array([0, 0]),
        "mapping_to_primitive": np.array([0, 0]),
        "primitive_lattice": np.eye(3),
        "transformation_matrix": np.eye(3),
        "origin_shift": np.zeros(3),
        "rotations": np.eye(3, dtype=int)[None, :, :],
        "translations": np.zeros((1, 3)),
    }
    sample = fields if legacy else SimpleNamespace(**fields)
    monkeypatch.setattr(spglib, "get_symmetry_dataset", lambda *args, **kw: sample)
    result = symmetry_dataset(np.eye(3), np.zeros((2, 3)), [1, 1])
    assert result.number == 229
    np.testing.assert_array_equal(result.mapping_to_primitive, [0, 0])
    with pytest.raises(AttributeError):
        _ = result.non_existent_value
    if not legacy:
        assert result is sample


@pytest.mark.parametrize("api", ["get_symmetry_dataset", "standardize_cell"])
@pytest.mark.parametrize("raises", (False, True))
def test_spglib_failure_becomes_value_error(monkeypatch, api, raises):
    import spglib
    from ..spglib import SpglibError

    def fail(*args, **kwargs):
        if raises:
            raise SpglibError("test failure")
        return None

    monkeypatch.setattr(spglib, api, fail)
    call = symmetry_dataset if api == "get_symmetry_dataset" else transform_cell
    with pytest.raises(ValueError, match="test failure" if raises else "spglib"):
        call(np.eye(3), [[0, 0, 0]], [1])


def test_standardize_preserves_spglib_arrays_without_recasting(monkeypatch):
    """The spglib boundary passes its already-typed output arrays through."""
    import spglib

    lattice = np.eye(3, dtype=np.float64)
    positions = np.array([[0., 0., 0.]], dtype=np.float64)
    kinds = np.array([4], dtype=np.int32)
    monkeypatch.setattr(
        spglib, "standardize_cell",
        lambda *args, **kwargs: (lattice, positions, kinds),
    )

    result = transform_cell(lattice, positions, kinds)
    assert result.cell is lattice
    assert result.scaled_positions is positions
    assert result.tags is kinds


def test_operation_permutations_accept_plain_python_input_lists():
    from ..spglib import symmetry_site_permutations

    table = symmetry_site_permutations(
        cell=[[2., 0., 0.], [0., 2., 0.], [0., 0., 2.]],
        scaled_positions=[[0., 0., 0.], [.5, .5, .5]],
        tags=[1, 1],
        rotations=[np.eye(3, dtype=np.intc)],
        translations=[np.zeros(3)],
    )
    np.testing.assert_array_equal(table, [[0, 1]])
