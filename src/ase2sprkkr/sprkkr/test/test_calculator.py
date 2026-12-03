import io
import os
import re
from datetime import datetime
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pytest
from ase import Atoms
from ase.build import bulk

from ...potentials.potentials import Potential
from ..build import semiinfinite_system
from ..calculator import FilenameTemplator, SPRKKR


def _fast_atoms(atoms, jrws=20, r1=2e-6):
    for site in atoms.sites:
        site.mesh.jrws = jrws
        site.mesh.r1 = r1


def _sprkkr_enabled():
    return not os.environ.get("DO_NOT_RUN_SPRKKR", "")


def _input_for_atoms(parameters, atoms):
    output = io.StringIO()
    parameters.save_to_file(output, atoms)
    return output.getvalue()


class TestCalculator:
    def test_filename_template_literal_percent(self):
        templator = FilenameTemplator(SPRKKR(), lambda: "SCF", lambda: "Fe")
        assert templator("runs/Fe%%T%%c_%T.inp") == "runs/Fe%T%c_SCF.inp"
        assert templator("%%%_%T") == "%_SCF"

        rendered = templator("%d")
        datetime.strptime(rendered, "%Y-%m-%d_%H:%M")
        assert templator("%d") == rendered

    def test_atoms_lazy_loads_string_potential(self):
        atoms = bulk("Fe")
        loaded_potential = type("LoadedPotential", (), {"atoms": atoms})()
        calculator = SPRKKR(potential="x.pot")

        assert calculator._potential == "x.pot"
        with patch.object(Potential, "from_file", return_value=loaded_potential) as from_file:
            assert calculator.atoms is atoms
            from_file.assert_called_once_with("x.pot")
            assert calculator._potential is loaded_potential
            assert calculator.atoms is atoms
            from_file.assert_called_once_with("x.pot")

    def test_save_input_rejects_atoms_with_explicit_potential(self):
        atoms = bulk("Fe")
        potential = Potential.from_atoms(bulk("Cu"))
        calculator = SPRKKR()

        for explicit_potential in (potential, "explicit.pot"):
            with pytest.raises(ValueError, match="both a potential and atoms"):
                calculator.save_input(atoms=atoms, potential=explicit_potential)

    @pytest.mark.slow
    def test_2d(self, calc_args):
        atoms = Atoms(
            symbols="C",
            positions=[[0, 0, 0]],
            cell=[[1, 0, 0], [0, 1, 0], [0, 0, 1]],
            pbc=[1, 1, 1],
        )
        slab = semiinfinite_system(atoms, repeat=2)
        assert np.max(slab.arrays["spacegroup_kinds"]) == 5

        calculator = SPRKKR(atoms=slab, **calc_args())
        _fast_atoms(slab)
        calculator.input_parameters.CONTROL.POTFIL = "xxx"
        text = _input_for_atoms(calculator.input_parameters, slab)
        assert re.search("NKTAB3D=5", text)
        assert not re.search(r"(?m)^\s*NKTAB=", text)

        if not _sprkkr_enabled():
            pytest.skip("SPR-KKR execution disabled by DO_NOT_RUN_SPRKKR")

        output = SPRKKR().calculate(
            slab,
            **calc_args(options={"EMIN": 8.0, "NITER": 1, "NKTAB3D": 4, "NE": 8}),
        )
        assert len(output.iterations) == 1

    @pytest.mark.slow
    def test_calculator(self, calc_args):
        atoms = bulk("Li")
        calculator = SPRKKR(atoms=atoms, **calc_args())
        _fast_atoms(atoms)

        # Reusing a path-only potential and rewriting a native INP are
        # covered by test_reused_input_paths_and_output_name. Retain the
        # distinct case: deriving a fresh POTFIL from calculator atoms.
        calculator.input_parameters = "SCF"
        _, inp_file, pot_file, _ = calculator.save_input()
        for filename in (inp_file, pot_file):
            os.utime(filename, ns=(1_000_000_000, 1_000_000_000))
        calculator.save_input(input_parameters=inp_file, potential=atoms.potential)
        assert all(Path(path).stat().st_mtime_ns != 1_000_000_000
                   for path in (inp_file, pot_file))

    @pytest.mark.slow
    def test_run(self, calc_args, tmp_path):
        if not _sprkkr_enabled():
            pytest.skip("SPR-KKR execution disabled by DO_NOT_RUN_SPRKKR")

        atoms = bulk("Li")
        calculator = SPRKKR(atoms=atoms, **calc_args(mpi=False))
        _fast_atoms(atoms)
        atoms.calc = calculator
        calculator.input_parameters.find("NITER").set(2)
        calculator.input_parameters.find("NKTAB").set(5)
        calculator.input_parameters.find("NE").set(8)
        assert isinstance(atoms.get_potential_energy(), float)
        # Keep a different persistent default to test the per-run override,
        # but avoid an accidental 100-iteration ASE calculation later.
        calculator.input_parameters.find("NITER").set(3)

        output = calculator.calculate(options={"NITER": 2}, mpi=4)
        assert len(output.iterations) == 2
        assert str(atoms.symbols) == str(output.atoms.symbols)
        assert not output.converged
        assert isinstance(output.potential, Potential)
        assert isinstance(output.calculator.potential_object, Potential)

        reread = SPRKKR.InputParameters.create("scf").read_output_from_file(output.output_file)
        assert output.output_file == reread.output_file
        assert len(reread.iterations) == 2
        output.plot(filename=str(tmp_path / "output_test_calc.png"))

        assert calculator.input_parameters.find("NITER")() == 3

        atoms = bulk("LiCl", "rocksalt", a=5.64) * (2, 1, 1)
        calculator = SPRKKR(atoms=atoms, **calc_args())
        output = calculator.calculate(options={"EMIN": -1.0, "NITER": 1, "NKTAB": 8, "NE": 8})
        assert len(output.iterations) == 1
        assert len(output.iterations[-1]["atomic_types"]) == 3
        for atomic_type in output.iterations[-1]["atomic_types"].values():
            assert len(atomic_type["orbitals"]) == 4
        assert str(atoms.symbols) == str(output.atoms.symbols)

        reread = SPRKKR.InputParameters.from_file(output.input_file).read_output_from_file(output.output_file)
        assert str(atoms.symbols) == str(reread.atoms.symbols)
        assert len(reread.iterations) == 1

    @pytest.mark.slow
    def test_phagen(self, calc_args, tmp_path):
        if not _sprkkr_enabled():
            pytest.skip("SPR-KKR execution disabled by DO_NOT_RUN_SPRKKR")

        calculator = SPRKKR(**calc_args())
        reference = Path(__file__).parents[2] / "potentials" / "examples" / "Au_single_type.pot"
        converged = tmp_path / "Au_converged.pot"
        converged.write_bytes(reference.read_bytes())
        assert Potential.from_file(converged).SCF_INFO.SCFSTATUS() == "CONVERGED"
        calculator.calculate(
            input_parameters="PHAGEN",
            potential=str(converged),
            options={"NKTAB": 6},
        )
        assert Path(f"{converged}_ex_sprkkr").is_file()
        assert Path(f"{converged}.only_coulomb_new").is_file()
