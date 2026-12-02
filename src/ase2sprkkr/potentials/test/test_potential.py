import io
import pickle
from datetime import datetime
from pathlib import Path

import numpy as np
import pytest
from ase import Atoms
from ase.constraints import FixAtoms
from ase.spacegroup import crystal

from ...sprkkr.calculator import SPRKKR
from ..potential_sections import PotentialSection
from ..potentials import Potential


EXAMPLES = Path(__file__).parent.parent / "examples"


def _calculation_args(tmp_path, *, options):
    # A lightweight input-preparation check; callers' options override defaults.
    return {
        "directory": tmp_path,
        "input_file": "output_test_calc.inp",
        "output_file": "output_test_calc.out",
        "potential_file": "output_test_calc.pot",
        "options": {"NKTAB": 5, "NE": 20, **options},
        "empty_spheres": False,
    }


class TestPotential:
    @pytest.mark.parametrize("cluster", [False, True])
    def test_grammar(self, cluster):
        from ..definitions.cluster import cluster_definition
        grammar = (cluster_definition if cluster else Potential.potential_definition).grammar()

        def check(expression, prefix=""):
            if "\n" in expression.whiteChars:
                raise AssertionError(
                    "The potential grammar has newline in whitespace, which is illegal:\n"
                    f" {expression}: {prefix}:{expression.whiteChars}"
                )
            if hasattr(expression, "expr"):
                check(expression.expr, prefix + ".expr")
            if hasattr(expression, "exprs"):
                for index, child in enumerate(expression.exprs):
                    check(child, prefix + f".exprs[{index}]")

        with grammar.acquire() as expression:
            check(expression)

    @pytest.mark.smoke
    def test_potential_round_trip(self):
        a = 5.64
        atoms = crystal(
            ["Na", "Cl"],
            [(0, 0, 0), (0.5, 0.5, 0.5)],
            spacegroup=225,
            cellpar=[a, a, a, 90, 90, 90],
        )

        potential = Potential.from_atoms(atoms)
        potential.atoms.symbols[0] = "K"
        output = io.StringIO()
        potential.save_to_file(output)
        output.seek(0)
        restored = Potential.from_file(output)

        assert restored.atoms is not None
        np.testing.assert_allclose(restored.atoms.cell, potential.atoms.cell)
        np.testing.assert_allclose(restored.atoms.positions, potential.atoms.positions)
        assert str(restored.atoms.symbols) == str(potential.atoms.symbols)

    def test_update_atoms_replaces_only_a_different_site_count(self):
        potential = Potential.from_file(EXAMPLES / "Au_single_type.pot")
        expected = potential.atoms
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

    def test_scf_convergence_status(self):
        # A small, converged native potential is enough to exercise the
        # SCF status transitions and serialization; FePt is much larger.
        potential = Potential.from_file(EXAMPLES / "Au_single_type.pot")
        atoms = potential.atoms

        assert atoms.sprkkr_is_scf_converged()

        potential.SCF_INFO.SCFSTATUS = "START"
        assert atoms.sprkkr_is_scf_converged()

        copied = atoms.copy()
        assert copied.has_potential()
        assert copied.potential is not potential
        assert copied.sprkkr_is_scf_converged()
        assert copied.has_potential()

        for status in ("ITR", "ITR-BULK", "ITR-L-BULK", "ITR-R-BULK", "ITR-I-ZONE"):
            potential.SCF_INFO.SCFSTATUS = status
            assert not atoms.sprkkr_is_scf_converged()

            saved = io.StringIO()
            potential.save_to_file(saved)
            assert potential.SCF_INFO.SCFSTATUS() == status
            saved.seek(0)
            assert Potential.from_file(saved).SCF_INFO.SCFSTATUS() == status

        potential.SCF_INFO.SCFSTATUS = "START"
        saved = io.StringIO()
        potential.save_to_file(saved)
        assert potential.SCF_INFO.SCFSTATUS() == "START"
        saved.seek(0)
        assert Potential.from_file(saved).SCF_INFO.SCFSTATUS() == "START"

    def test_2d(self, tmp_path):
        potential = Potential.from_file(EXAMPLES / "GeTe.pot")
        # Exercise input preparation for this real 2D potential without running
        # an expensive GeTe SCF. A small 2D native execution is already covered
        # by sprkkr/test/test_calculator.py::TestCalculator::test_2d.
        SPRKKR().save_input(
            potential=potential,
            **_calculation_args(
                tmp_path,
                options={"NITER": 1, "NKTAB": 5, "NE": 5, "TOL": 1e-2},
            ),
        )
        input_text = (tmp_path / "output_test_calc.inp").read_text()
        assert "NKTAB3D=5" in input_text
        assert (tmp_path / "output_test_calc.pot").is_file()
        written = Potential.from_file(tmp_path / "output_test_calc.pot")
        assert written.atoms is not None
        assert len(written.atoms.regions["left"]) == len(potential.atoms.regions["left"])
        assert len(written.atoms.regions["right"]) == len(potential.atoms.regions["right"])

    def test_potential_data(self):
        path = EXAMPLES / "FePt.new.pot"
        potential = Potential.from_file(path)
        assert potential.atoms.sites[0].potential is not None
        assert potential.atoms.sites[0].charge is not None
        assert potential.atoms.sites[-1].potential is not None
        assert potential.atoms.sites[-1].charge is not None

        original_bt = np.array(potential.atoms.sites[1].potential.bt, copy=True)
        potential.atoms.sites[1].potential.bt = -original_bt
        saved = io.StringIO()
        potential.save_to_file(saved)
        saved.seek(0)
        restored = Potential.from_file(saved)

        np.testing.assert_allclose(
            restored.atoms.sites[1].potential.bt,
            -original_bt,
        )
        assert not np.allclose(
            restored.atoms.sites[1].potential.bt,
            original_bt,
        )

    def test_examples(self):
        potential_files = list(EXAMPLES.glob("*.pot"))
        assert len(potential_files) >= 2
        host = Potential.from_file(EXAMPLES / "Fe3CoFe3.host.pot")

        for path in potential_files:
            potential = (
                Potential.from_file(path, host=host)
                if Potential.is_cluster_file(path)
                else Potential.from_file(path)
            )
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

