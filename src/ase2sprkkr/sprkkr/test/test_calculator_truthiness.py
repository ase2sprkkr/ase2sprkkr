from types import SimpleNamespace
from unittest.mock import Mock

import numpy as np
from ase import Atoms
from ase.build import bulk
import pytest

from ...potentials.definitions.sections.sites import SitesSection
from ...potentials.potentials import Potential
from .. import _preparation as preparation
from ..atoms_region import AtomsRegion
from ..calculator import SPRKKR
from ..configuration import ConfigurationSectionTrait
from ..io_data import ReadIoData, WriteIoData
from ..sprkkr_atoms import SPRKKRAtoms


def test_empty_atoms_are_explicit_through_calculation_preparation(monkeypatch, tmp_path):
    atoms = Atoms()
    default_atoms = bulk("Fe")
    with pytest.raises(ValueError, match="both atoms and potential"):
        SPRKKR(atoms=atoms, potential=SimpleNamespace(atoms=default_atoms))

    calculator = SPRKKR(atoms=default_atoms)
    calculator.potential = SimpleNamespace(atoms=atoms)
    assert calculator.atoms is atoms
    seen = []
    generated = SimpleNamespace(atoms=atoms)
    monkeypatch.setattr(Potential, "from_atoms", staticmethod(lambda value: seen.append(value) or generated))
    calculator.potential = None
    assert calculator.potential is generated
    resolved = preparation.resolve_potential_and_atoms(
        potential=None, atoms=atoms, potential_file=None,
        default_potential=None, default_atoms=default_atoms,
        restart_scf=False, directory=tmp_path,
    )
    assert resolved.potential is generated and resolved.atoms is atoms
    assert resolved.geometry is resolved.filename is None
    assert seen == [atoms, atoms]
    generated.atoms = default_atoms
    assert resolved.atoms is default_atoms
    generated.atoms = atoms

    calls = []
    monkeypatch.setattr(preparation, "add_empty_spheres", lambda value, **kw: calls.append((value, kw)))
    preparation.resolve_empty_spheres(input_parameters=None, atoms=resolved.atoms,
                                      empty_spheres=True)
    assert calls == [(atoms, {})]
    monkeypatch.setattr(preparation, "filename_from_symbols", lambda symbols: "empty")
    assert preparation.symbols_for_filenames(
        atoms, input_parameters=None, input_file=None, potential_file=None,
        default_input_file=None, default_potential_file=None,
    ) == "empty"


def test_empty_atoms_remain_explicit_during_native_io_and_region_setup(monkeypatch):
    atoms = Atoms()
    read_data = ReadIoData()
    handler = Mock()
    read_data.apply_on_atoms(handler, atoms)
    handler.assert_called_once_with(atoms)
    assert read_data._postponed == [handler]

    set_atoms = Mock()
    monkeypatch.setattr(AtomsRegion, "set_atoms", set_atoms)
    region = AtomsRegion("empty", slice(None), np.eye(3), atoms=atoms)
    set_atoms.assert_called_once_with(atoms, True)
    assert region.atoms is atoms and set_atoms.call_args.args[0] is atoms

    read_data["lattice.alat"] = 1.0
    read_data.update_atoms = Mock()
    options = {
        "SCALED_ATOMIC_POSITIONS": lambda: np.empty((0, 3)),
        "BASSCALE": lambda: np.ones(3),
    }
    assert SitesSection._update_atoms(options, atoms, read_data) is None
    read_data.update_atoms.assert_not_called()
    assert len(atoms) == 0

    io_data = WriteIoData(atoms)
    trait = ConfigurationSectionTrait()
    trait._set_from_atoms = Mock()
    assert trait.set_from_atoms(atoms, io_data) is io_data
    trait._set_from_atoms.assert_called_once_with(atoms, io_data)
    assert isinstance(atoms, SPRKKRAtoms)
    assert trait._set_from_atoms.call_args.args[0] is atoms
    assert trait._set_from_atoms.call_args.args[1] is io_data
