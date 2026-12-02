"""Crystal symmetry, site ownership, ASE-array policy, and CLI tests."""

import argparse
import warnings
from unittest.mock import patch

import numpy as np
import pytest
from ase.build import bulk
from ase.io import write, read

from ..sprkkr_atoms import SPRKKRAtoms
from ..symmetry import SymmetryError, analyze_symmetry
from ase2sprkkr_cli.commands import symmetry as symmetry_command


@pytest.mark.parametrize("symmetry", [None, False, True])
def test_primitive_bcc_preserves_uninitialized_source(symmetry):
    from ase import Atoms

    original = bulk("Fe", "bcc", a=2.87, cubic=True)
    if symmetry is not None:
        original = SPRKKRAtoms(original, symmetry=symmetry)
        assert not original.are_sites_inited()
        info = original.spacegroup_info
    original.info["label"] = {"sample": ["alpha"]}
    before = original.positions.copy()
    with patch.object(original, "copy", side_effect=AssertionError("copy was called")), \
         patch.object(SPRKKRAtoms, "promote_ase_atoms", side_effect=AssertionError("promotion was called")):
        analysis = analyze_symmetry(original)
    assert analysis.dataset.number == 229
    if symmetry is not None:
        assert original.spacegroup_info is info and info._dataset is None
        assert not original.are_sites_inited()
    else:
        assert all(not isinstance(value, Atoms) for value in vars(analysis).values())
        assert type(original) is Atoms

    primitive = analysis.find_primitive(original)
    assert isinstance(primitive, SPRKKRAtoms)
    assert len(primitive) == 1 and len(original) == 2
    if symmetry is not None:
        assert not original.are_sites_inited()
    np.testing.assert_allclose(original.positions, before)
    assert primitive.sites[0].site_type.atoms is primitive
    assert primitive.info["label"] == {"sample": ["alpha"]}
    primitive.info["label"]["sample"].append("beta")
    assert original.info["label"] == {"sample": ["alpha"]}


def test_occupation_copy_independence():
    original = SPRKKRAtoms(
        bulk("Fe", "bcc", a=2.87).repeat((2, 1, 1)), symmetry=False,
    )
    original.sites[0].occupation = {"Fe": 0.5, "Ni": 0.5}
    original.sites[1].occupation = {"Ni": 0.5, "Fe": 0.5}
    old_type = original.sites[0].site_type
    assert old_type is not original.sites[1].site_type
    assert len(analyze_symmetry(original).find_primitive(original)) == 2
    with pytest.warns(RuntimeWarning, match="Occupation equivalence discarded"):
        result = analyze_symmetry(original, equivalence="occupation").find_primitive(original)
    assert len(result) == 1
    assert result.sites[0].occupation.to_dict(True) == {"Fe": 0.5, "Ni": 0.5}
    assert result.sites[0].site_type is not old_type
    assert result.sites[0].site_type.atoms is result
    result.sites[0].occupation = {"Fe": 1.0}
    assert original.sites[0].occupation.to_dict(True) == {"Fe": 0.5, "Ni": 0.5}


def test_site_type_sharing_in_expanded_cell():
    atoms = SPRKKRAtoms(bulk("Cu", "fcc", a=3.6), symmetry=False)
    atoms.set_array("custom", np.asarray([12]))
    analysis = analyze_symmetry(atoms)
    output = analysis.standardize(atoms)
    assert len(analysis.idealize(atoms)) == len(atoms)
    assert len(analysis.standardize(atoms, idealize=True)) == len(output) == 4
    np.testing.assert_array_equal(output.arrays["custom"], [12] * 4)
    assert output.sites[0].site_type.atoms is output
    assert all(site.site_type is output.sites[0].site_type for site in output.sites)
    assert output.sites[0].site_type is not atoms.sites[0].site_type


def test_ase_array_policies_are_explicit():
    atoms = bulk("Fe", "bcc", a=2.87, cubic=True)
    atoms.set_array("custom", np.asarray([1.0, 2.0]))
    analysis = analyze_symmetry(atoms)
    ideal = analysis.idealize(atoms)
    assert type(ideal) is type(atoms) and ideal is not atoms
    assert len(ideal) == len(atoms)
    np.testing.assert_array_equal(ideal.arrays["custom"], [1., 2.])
    np.testing.assert_array_equal(atoms.arrays["custom"], [1., 2.])
    np.testing.assert_allclose(ideal.cell, atoms.cell)

    with pytest.raises(SymmetryError, match="custom"):
        analysis.find_primitive(atoms)

    with pytest.warns(RuntimeWarning, match="first representative"):
        first = analysis.find_primitive(atoms, ase_arrays="choose-first")
    assert list(first.arrays["custom"]) == [1.0]

    with pytest.warns(RuntimeWarning, match="Discarded ASE"):
        discarded = analysis.find_primitive(atoms, ase_arrays="discard")
    assert "custom" not in discarded.arrays

    atoms.set_array("custom", np.asarray([7.0, 7.0]))
    equal = analyze_symmetry(atoms).find_primitive(atoms)
    assert list(equal.arrays["custom"]) == [7.0]


def test_idealize_warns_for_electronic_data_only_when_geometry_changes():
    atoms = SPRKKRAtoms(bulk("Fe", "bcc", a=2.87), symmetry=False)
    atom_type = atoms.sites[0].site_type.atomic_type(0)
    atom_type.potential = np.ones((2, len(atom_type.mesh)))
    analysis = analyze_symmetry(atoms)
    from ...bindings.spglib import TransformedCell
    source = atoms
    fake = TransformedCell(
        source.cell.array, source.get_scaled_positions(wrap=True), analysis.site_tags,
    )

    with patch("ase2sprkkr.sprkkr.symmetry.idealize_cell", return_value=(fake, True)):
        with pytest.warns(RuntimeWarning, match="new SCF"):
            result = analysis.idealize(atoms)
    assert result.sites[0].site_type.atomic_type(0).potential is not None

    with patch("ase2sprkkr.sprkkr.symmetry.idealize_cell", return_value=(fake, False)):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            analysis.idealize(atoms)
    assert not any("new SCF" in str(w.message) for w in caught)


def test_nonperiodic_is_rejected():
    atoms = bulk("Fe", "bcc", a=2.87)
    atoms.pbc = (True, True, False)
    with pytest.raises(SymmetryError, match="periodic"):
        analyze_symmetry(atoms)


def test_ase_equality_only_within_translation_classes():
    from ase import Atoms

    # Two inequivalent primitive sites, each repeated along a.
    atoms = Atoms(
        "Fe4",
        scaled_positions=[
            [0., 0., 0.], [.25, .2, .1],
            [.5, 0., 0.], [.75, .2, .1],
        ],
        cell=[4., 3., 3.], pbc=True,
    )
    atoms.set_array("local", np.array([10, 20, 10, 20]))
    primitive = analyze_symmetry(atoms).find_primitive(atoms)
    assert len(primitive) == 2
    assert sorted(primitive.arrays["local"].tolist()) == [10, 20]
    atoms.arrays["local"][2] = 30
    with pytest.raises(SymmetryError, match="local"):
        analyze_symmetry(atoms).find_primitive(atoms)


def test_ase_array_policy_can_choose_initial_magmoms():
    atoms = bulk("Fe", "bcc", a=2.87, cubic=True)
    atoms.set_initial_magnetic_moments([2.0, -2.0])
    from ..site_equivalence import site_equivalence_tags
    strict_tags = site_equivalence_tags(atoms)
    relaxed_tags = site_equivalence_tags(atoms, equivalence="occupation")
    assert strict_tags[0] != strict_tags[1]
    assert relaxed_tags[0] == relaxed_tags[1]
    strict = analyze_symmetry(atoms).find_primitive(atoms)
    assert len(strict) == 2
    np.testing.assert_allclose(np.sort(strict.get_initial_magnetic_moments()), [-2., 2.])
    analysis = analyze_symmetry(atoms, equivalence="occupation")
    with pytest.raises(SymmetryError, match="initial_magmoms"):
        analysis.find_primitive(atoms)
    with pytest.warns(RuntimeWarning, match="initial_magmoms"):
        result = analysis.find_primitive(atoms, ase_arrays="choose-first")
    assert len(result) == 1
    assert result.get_initial_magnetic_moments()[0] in (2.0, -2.0)


def test_primitive_conversion_copies_radial_potential_independently():
    atoms = SPRKKRAtoms(
        bulk("Fe", "bcc", a=2.87, cubic=True), symmetry=True,
    )
    source_type = atoms.sites[0].site_type
    atype = source_type.atomic_type(0)
    atype.potential = np.ones((2, len(atype.mesh)))

    primitive = analyze_symmetry(atoms).find_primitive(atoms)
    target_type = primitive.sites[0].site_type
    target_atomic = target_type.atomic_type(0)
    assert target_type is not source_type
    assert target_type.atoms is primitive
    assert target_atomic.potential is not atype.potential
    np.testing.assert_allclose(
        target_atomic.potential.raw_value,
        atype.potential.raw_value,
    )


@pytest.mark.parametrize("structure, sheared", [("NaCl", False), ("C", False), ("C", True)])
def test_real_spglib_primitive_and_conventional_with_shifted_origin(
    structure, sheared,
):
    if structure == "NaCl":
        atoms = bulk("NaCl", "rocksalt", a=5.64)
    else:
        atoms = bulk("C", "diamond", a=3.57)
    if sheared:
        cartesian = atoms.positions.copy()
        atoms.set_cell(np.array([[1, 1, 0], [0, 1, 0], [0, 0, 1]]) @ atoms.cell.array, scale_atoms=False)
        np.testing.assert_allclose(atoms.positions, cartesian)
    atoms.set_array("local", np.array([7, 13]))
    atoms.set_scaled_positions(atoms.get_scaled_positions() + [.173, .221, .091])
    analysis = analyze_symmetry(atoms)
    primitive = analysis.find_primitive(atoms)
    conventional = analysis.standardize(atoms)
    assert len(primitive) == 2 and len(conventional) == 8
    np.testing.assert_array_equal(np.sort(conventional.arrays["local"]), [7] * 4 + [13] * 4)
    np.testing.assert_allclose(
        abs(np.linalg.det(primitive.cell)),
        abs(np.linalg.det(atoms.cell)),
        rtol=1e-6,
    )
    np.testing.assert_allclose(
        abs(np.linalg.det(conventional.cell)),
        4 * abs(np.linalg.det(primitive.cell)),
        rtol=1e-6,
    )


def test_potential_serialization_roundtrip_after_cell_conversion():
    import io
    from ...potentials.potentials import Potential

    atoms = bulk("NaCl", "rocksalt", a=5.64, cubic=True)
    analysis = analyze_symmetry(atoms)
    transformed = analysis.find_primitive(atoms)
    assert analysis.dataset.number == 225
    assert len(atoms) == 8 and len(transformed) == 2
    assert set(transformed.get_chemical_symbols()) == {"Na", "Cl"}
    buffer = io.StringIO()
    Potential.from_atoms(transformed).save_to_file(buffer)
    buffer.seek(0)
    restored = Potential.from_file(buffer).atoms
    assert len(restored) == 2
    np.testing.assert_allclose(restored.cell, transformed.cell)
    np.testing.assert_allclose(restored.positions, transformed.positions)
    assert sorted(restored.get_chemical_symbols()) == ["Cl", "Na"]


def test_analysis_with_partial_sites_never_repairs_source_in_place():
    atoms = SPRKKRAtoms(bulk("Fe", "bcc", a=2.87, cubic=True), symmetry=False)
    original = atoms.sites.copy()
    partial = original.copy()
    partial[0] = 0
    atoms.set_array("sprkkr_sites_data", partial)
    analysis = analyze_symmetry(atoms)
    assert analysis.dataset is not None
    assert atoms.arrays["sprkkr_sites_data"][0] == 0
    assert atoms.arrays["sprkkr_sites_data"][1] is original[1]


@pytest.mark.parametrize("geometry", [True, False])
def test_analysis_rejects_atoms_changed_after_dataset_was_computed(geometry):
    atoms = bulk("Fe", "bcc", a=2.87, cubic=True)
    analysis = analyze_symmetry(atoms)
    if geometry:
        atoms.positions[0, 0] += 0.1
    else:
        atoms.set_initial_magnetic_moments([1.0, -1.0])
    with pytest.raises(SymmetryError, match="Geometry changed" if geometry else "Site classification changed"):
        analysis.find_primitive(atoms)


def test_declared_cif_symmetry_handles_legacy_and_modern_tags():
    info = {
        "_Space_Group.IT_number": 225,
        "_space_group.name_H-M_alt": "F m -3 m",
        "_space_group.name_Hall": "-F 4 2 3",
        "_space_group_symop.operation_xyz": ["x,y,z", "-x,-y,-z"],
    }
    assert symmetry_command._declared_cif_symmetry(info) == {
        "number": 225,
        "hermann_mauguin": "F m -3 m",
        "hall": "-F 4 2 3",
        "operations": ["x,y,z", "-x,-y,-z"],
    }
    legacy = {
        "_symmetry_Int_Tables_number": 229,
        "_symmetry_space_group_name_H-M": "I m -3 m",
        "_symmetry_equiv_pos_as_xyz": "x,y,z",
    }
    assert symmetry_command._declared_cif_symmetry(legacy) == {
        "number": 229,
        "hermann_mauguin": "I m -3 m",
        "operations": ["x,y,z"],
    }
    assert symmetry_command._declared_cif_symmetry(
        {"_space_group_IT_number": "?", "_cell_length_a": 3.5}
    ) is None


@pytest.mark.parametrize("extension", ["cif", "traj"])
def test_cli_reports_symmetry_and_preserves_cif_metadata(tmp_path, capsys, extension):
    import json

    source = tmp_path / f"bcc.{extension}"
    report_path = tmp_path / "symmetry.json"
    primitive = tmp_path / "primitive.cif"
    ideal = tmp_path / "ideal.cif"
    write(source, bulk("Fe", "bcc", a=2.87, cubic=True))

    parser = argparse.ArgumentParser()
    symmetry_command.parser(parser)
    symmetry_command.run(parser.parse_args([str(source), "--operations", "--report", str(report_path)]))
    printed = capsys.readouterr().out
    result = json.loads(report_path.read_text(encoding="utf-8"))
    assert result["spacegroup_number"] == 229
    if extension == "cif":
        assert result["cif_declared_symmetry"]["number"] == 1
        assert result["cif_declared_symmetry"]["hermann_mauguin"] == "P 1"
        assert "CIF-declared space group: P 1 (No. 1)" in printed
        assert "Space group (calculated):" in printed
        assert "numbers differ" in printed and "CIF operation 1:" in printed
        symmetry_command.run(parser.parse_args([str(source), "--primitive", "-o", str(primitive)]))
        symmetry_command.run(parser.parse_args([str(source), "--idealize", "-o", str(ideal)]))
        assert len(read(primitive)) == 1 and len(read(ideal)) == 2
    else:
        assert "cif_declared_symmetry" not in result and "CIF-declared" not in printed
