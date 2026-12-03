import io
import pickle
from datetime import datetime
from pathlib import Path

import numpy as np
import pytest
from ase import Atoms
from ase.build import bulk
from ase.constraints import FixAtoms
from ase.spacegroup import crystal

from ...sprkkr.sprkkr_atoms import SPRKKRAtoms
from ...sprkkr.calculator import SPRKKR
from ..potential_sections import PotentialSection
from ..potentials import Potential


EXAMPLES = Path(__file__).parent.parent / "examples"


class TestPotential:
    @pytest.mark.smoke
    @pytest.mark.parametrize("mixed", [False, True])
    def test_potential_round_trip(self, tmp_path, mixed):
        if mixed:
            atoms = SPRKKRAtoms.promote_ase_atoms(bulk("Cu", a=3.6))
            occupation = {"Cu": 0.75, "Ni": 0.25}
            atoms.sites[0].occupation.set(occupation)
            SPRKKR(atoms=atoms).save_input(
                input_file="Cu.inp", potential_file="Cu.pot", directory=tmp_path, empty_spheres=False,
                options={"SITES.NL": 3, "TAU.BZINT": "POINTS", "TAU.NKTAB3D": 500,
                         "SCF.VXC": "VWN", "SCF.NITER": 200, "SCF.MIX": 0.1,
                         "SCF.MIXOP": 0.1, "SCF.TOL": 1e-5},
            )
            assert (tmp_path / "Cu.inp").is_file()
            output = tmp_path / "Cu.pot"
            assert output.is_file()
        else:
            atoms = crystal(
                ["Na", "Cl"], [(0, 0, 0), (0.5, 0.5, 0.5)], spacegroup=225,
                cellpar=[5.64, 5.64, 5.64, 90, 90, 90],
            )
            potential = Potential.from_atoms(atoms)
            potential.atoms.symbols[0] = "K"
            atoms = potential.atoms
            output = io.StringIO()
            potential.save_to_file(output)
            output.seek(0)

        restored = Potential.from_file(output).atoms
        assert restored is not None
        np.testing.assert_allclose(restored.cell, atoms.cell)
        np.testing.assert_allclose(restored.positions, atoms.positions)
        assert str(restored.symbols) == str(atoms.symbols)
        if mixed:
            assert {str(symbol): value for symbol, value in restored.sites[0].occupation.items()} == pytest.approx(occupation)

    def test_single_type_and_attached_electronic_state(self):
        potential = Potential.from_file(EXAMPLES / "Au_single_type.pot")
        expected = potential.atoms
        target = Atoms(numbers=expected.numbers, positions=expected.positions)
        assert potential.update_atoms(target) is target
        np.testing.assert_allclose(target.positions, expected.positions)

        wrong_count = Atoms("Au" * (len(expected) + 1))
        replacement = potential.update_atoms(wrong_count)
        assert replacement is not wrong_count
        assert len(replacement) == len(expected)
        np.testing.assert_allclose(replacement.positions, expected.positions)

        class RejectPositions(FixAtoms):
            def adjust_positions(self, atoms, newpositions):
                raise ValueError("positions rejected by constraint")

        target.set_constraint(RejectPositions(indices=[0]))
        with pytest.raises(ValueError, match="positions rejected by constraint"):
            potential.update_atoms(target)

        assert potential.atoms is expected
        site = potential.atoms.sites[0]
        atomic_type = site.atomic_type(0)
        row = potential.TYPES.DATA()[0]
        assert atomic_type.symbol == row["TXT"]
        assert atomic_type.atomic_number == row["ZT"]
        assert atomic_type.n_core == row["NCORT"]
        assert atomic_type.n_valence == row["NVALT"]
        assert atomic_type.n_semicore == row["NSEMCORSHLT"]
        np.testing.assert_allclose(
            site.site_type.mesh.to_tuple(), tuple(potential.MESH_INFORMATION.DATA()[0])
        )
        np.testing.assert_allclose(
            site.site_type.reference_system.to_tuple(), tuple(potential["REFERENCE SYSTEM"].DATA()[0])
        )
        atoms = potential.atoms
        assert atoms.sprkkr_is_scf_converged()
        atoms.sprkkr_scf["SCFSTATUS"] = "START"
        assert atoms.sprkkr_has_converged_data() and not atoms.sprkkr_is_scf_converged()
        copied = atoms.copy()
        assert copied.sprkkr_scf is not atoms.sprkkr_scf
        assert copied.sprkkr_scf["EF"] == atoms.sprkkr_scf["EF"]
        copied.sprkkr_scf["EF"] = 1.23
        assert copied.sprkkr_scf["EF"] != atoms.sprkkr_scf["EF"]
        assert copied.has_potential()
        assert copied.potential is not potential
        assert copied.sprkkr_has_converged_data() and not copied.sprkkr_is_scf_converged()
        for status in ("ITR", "ITR-BULK", "ITR-L-BULK", "ITR-R-BULK", "ITR-I-ZONE"):
            atoms.sprkkr_scf["SCFSTATUS"] = status
            assert not atoms.sprkkr_is_scf_converged()

    def test_2d(self, tmp_path):
        potential = Potential.from_file(EXAMPLES / "GeTe.pot")
        atoms = potential.atoms
        assert str(atoms.symbols) == "GeXTeX" * 8 + "GeXTeX13"
        assert len(atoms.regions["left"]) == len(atoms.regions["right"]) == 4
        # Real 2D structure round trip; calculator preparation and TAU
        # integration are exercised in the calculator's 2D scenario.
        path = tmp_path / "roundtrip.pot"
        potential.save_to_file(path)
        restored = Potential.from_file(path).atoms
        np.testing.assert_allclose(atoms.cell, restored.cell)
        np.testing.assert_allclose(atoms.positions, restored.positions)
        assert str(atoms.symbols) == str(restored.symbols)
        for side in ("left", "right"):
            assert len(restored.regions[side]) == 4
            np.testing.assert_allclose(atoms.regions[side].cell, restored.regions[side].cell)

    def test_examples(self):
        # Dedicated tests already parse and reconstruct atoms from these native
        # files. Keep this sweep for the remaining examples and new fixtures.
        covered = {"Au_single_type.pot", "GeTe.pot", "fp_new.pot", "FePt.new.pot",
                   "Fe3CoFe3.host.pot", "Fe3CoFe3.clu.iterating.pot", "Fe3CoFe3.clu.pot", "Fe.fullpot.pot"}
        host = Potential.from_file(EXAMPLES / "Fe3CoFe3.host.pot")
        for path in EXAMPLES.glob("*.pot"):
            if path.name not in covered:
                potential = Potential.from_file(path, host=host)
                assert isinstance(potential, Potential)
                assert potential.atoms.positions.shape[0] > 0

    def test_sequence(self):
        potential = Potential()
        option = potential.HEADER.FORMAT
        option_class = type(option)

        assert potential.HEADER.FORMAT.VERSION == 9
        potential.HEADER.FORMAT.VERSION = 5
        assert potential.HEADER.FORMAT.VERSION == 5
        potential.HEADER.FORMAT[0] = 8
        assert potential.HEADER.FORMAT.VERSION == 8
        assert type(potential.HEADER.FORMAT.DATE) is datetime
        assert type(potential.HEADER.FORMAT[1]) is datetime

        restored = pickle.loads(pickle.dumps(option))
        assert type(restored) is option_class
        assert restored.VERSION == 8
        assert type(restored.DATE) is datetime

    def test_reset(self):
        potential = Potential.from_file(EXAMPLES / "fp_new.pot")
        potential.atoms.sites[0].mesh.r1 = 1.0
        potential.MESH_INFORMATION.DATA()[0][0] = 2.0
        assert potential.SCF_INFO.SCFSTATUS() != "START"

        # reset() clears non-mandatory potential properties but keeps the
        # mandatory structural information.
        potential.reset()
        assert potential.atoms.sites[0].mesh.r1 == 2.0
        assert potential.MESH_INFORMATION.DATA()[0][0] == 2.0
        assert len(potential.CHARGE) == 6
        assert len(potential.POTENTIAL) == 6
        assert isinstance(potential.LATTICE, PotentialSection)
        assert potential.SCF_INFO.SCFSTATUS() == "START"

        potential.atoms.sprkkr_reset_potential()
        assert potential.MESH_INFORMATION.DATA()[0][0] == potential.atoms.sites[0].mesh.r1
        assert potential.atoms.sites[0].mesh.r1 != 1.0
        assert potential.MESH_INFORMATION.DATA()[0][0] != 2.0
        assert potential.SCF_INFO.SCFSTATUS() == "START"
        assert len(potential.POTENTIAL) == 0
        assert len(potential.CHARGE) == 0
        assert len(potential.MOMENTS) == 0
        assert not potential.atoms.sprkkr_is_scf_converged()
        assert all(
            atomic_type.potential is None
            and atomic_type.charge is None
            and atomic_type.moments is None
            for site in potential.atoms.sites
            for atomic_type in site.occupation.atomic_types()
        )


@pytest.mark.parametrize("mode,field", [
    ("BROOKS", "vector_potential"),
    ("BREIT", "breit_potential"),
    ("DMFT", None),
])
def test_periodic_orbital_blocks_round_trip_through_atomic_type(mode, field):
    potential = Potential.from_file(EXAMPLES / "Au_single_type.pot")
    potential.atoms.sprkkr_scf["ORBPOL"] = "NONE" if mode == "BREIT" else mode
    potential.atoms.sprkkr_scf["BREITINT"] = mode == "BREIT"
    typ = potential.atoms.sites[0].atomic_type(0)
    typ.lopt = 2 if mode != "BREIT" else None
    if field is not None:
        shape = (2, len(typ.mesh)) if mode == "BROOKS" else (3, 2, len(typ.mesh))
        values = np.arange(np.prod(shape), dtype=float).reshape(shape)
        setattr(typ, field, values)
    output = io.StringIO()
    potential.save_to_file(output)
    restored = Potential.from_string(output.getvalue()).atoms.sites[0].atomic_type(0)
    assert restored.lopt == typ.lopt
    if field is not None:
        np.testing.assert_array_equal(getattr(restored, field).raw_value, values)
        assert getattr(restored, field).mesh is restored.mesh
