from __future__ import annotations

import io
from pathlib import Path

import pytest
from ase import Atoms
from ase.build import bulk
from kkrunner.files.fingerprints import file_fingerprint

from ase2sprkkr.potentials import potential_base
from ase2sprkkr.potentials.potentials import PeriodicPotential, Potential, PotentialFileChanged
from ase2sprkkr.sprkkr.configuration import ConfigurationFile


def _example_potential():
    return Path(__file__).parent.parent / "examples" / "FePt.new.pot"


def test_potential_attachment_sharing_and_reassignment():
    from ase2sprkkr.sprkkr.calculator import SPRKKR

    fresh = bulk("Fe")
    generated = Potential.from_atoms(fresh)
    assert generated is fresh.potential is SPRKKR(atoms=fresh).potential
    assert Potential.from_atoms(fresh) is generated

    attached = Potential.from_file(_example_potential())
    atoms = attached.atoms

    assert atoms.has_potential() and atoms.potential is attached

    # A second potential may use these atoms without replacing their owner.
    second = Potential.from_file(_example_potential(), atoms=atoms)
    assert second.atoms is attached.atoms is atoms and atoms.potential is attached

    # Reassigning a separate potential must not detach the first one.
    new_atoms = atoms.copy()
    standalone = Potential(atoms=atoms, set_from_atoms=False)
    atoms.sprkkr_scf["SCFSTATUS"] = "ITR"
    standalone.set_from_atoms(atoms)
    assert not attached.is_scf_converged()
    assert standalone.SCF_INFO.SCFSTATUS() == "ITR"
    assert new_atoms.sprkkr_scf["SCFSTATUS"] == "CONVERGED"
    standalone.atoms = new_atoms
    assert standalone.atoms is new_atoms and attached.atoms is atoms
    assert atoms.potential is attached
    assert new_atoms.potential is not attached and new_atoms.potential.atoms is new_atoms

    first = SPRKKR(potential=attached)
    second = first.copy_with_potential(attached)
    second.atoms = atoms
    assert second.potential is attached
    second.atoms = new_atoms
    assert second.potential is new_atoms.potential
    assert first.potential is attached and first.atoms is attached.atoms is atoms
    first.potential = False
    assert first.potential is False and first.atoms is atoms
    first.potential = None
    assert first.potential is attached
    # The explicit potential is authoritative even when reassigned externally.
    first.potential = standalone
    standalone.atoms = atoms
    assert first.atoms is atoms and first.potential is standalone


def test_empty_atoms_are_explicit_set_from_atoms_input(monkeypatch):
    attached = Atoms("Fe")
    empty = Atoms()
    potential = Potential(atoms=attached, set_from_atoms=False)
    promoted = []

    monkeypatch.setattr(
        potential_base.SPRKKRAtoms,
        "promote_ase_atoms",
        lambda atoms: promoted.append(atoms) or atoms,
    )
    monkeypatch.setattr(Atoms, "update_sites_from_symbols", lambda self: None, raising=False)
    monkeypatch.setattr(potential_base.WriteIoData, "has_converged_data", lambda self: False)
    monkeypatch.setattr(potential_base.WriteIoData, "has_electronic_data", False)
    monkeypatch.setattr(ConfigurationFile, "set_from_atoms", lambda self, atoms, io_data: None)

    potential.set_from_atoms(empty)

    assert promoted == [empty]


def test_save_to_file_synchronizes_atoms_once(monkeypatch):
    potential = Potential(atoms=Atoms("Fe"), set_from_atoms=False)
    empty = Atoms()
    calls = []

    monkeypatch.setattr(
        PeriodicPotential,
        "set_from_atoms",
        lambda self, atoms=None, io_data=None: calls.append(atoms),
    )
    monkeypatch.setattr(
        ConfigurationFile,
        "save_to_file",
        lambda self, file, atoms=None, *, validate="save": file,
    )

    for kwargs, expected in (({}, None), ({"atoms": empty}, empty), ({"atoms": False}, False)):
        calls.clear()
        potential.save_to_file(io.StringIO(), **kwargs)
        assert calls == ([] if expected is False else [expected])


@pytest.mark.parametrize("check", ("observed", "during_read"))
def test_file_unchanged_check_contract(monkeypatch, tmp_path, check):
    path = tmp_path / "potential.pot"
    path.write_bytes(_example_potential().read_bytes())
    original = file_fingerprint(path)
    if check == "observed":
        with monkeypatch.context() as patch:
            patch.setattr(potential_base, "file_fingerprint",
                          lambda _: pytest.fail("fingerprinting must be disabled by default"))
            assert isinstance(Potential.from_file(path), PeriodicPotential)
        potential = Potential.from_file(path, check_file_unchanged=original)
        replacement = path.with_suffix(".replacement")
        replacement.write_bytes(path.read_bytes())
        replacement.replace(path)
        with pytest.raises(PotentialFileChanged, match="changed while"):
            Potential.from_file(path, check_file_unchanged=original)
    else:
        fingerprints = iter((original, original._replace(size=original.size + 1)))
        monkeypatch.setattr(potential_base, "file_fingerprint", lambda _: next(fingerprints))
        with pytest.raises(PotentialFileChanged, match="changed while it was being read"):
            Potential.from_file(path, check_file_unchanged=True)
        return
    assert isinstance(potential, PeriodicPotential)
    assert potential.atoms is not None



@pytest.mark.parametrize("embedded", (False, True))
def test_common_potential_conversion_contract(embedded):
    examples = _example_potential().parent
    host = Potential.from_file(examples / "Fe3CoFe3.host.pot") if embedded else None
    path = examples / "Fe3CoFe3.clu.iterating.pot" if embedded else _example_potential()
    potential = Potential.from_file(path, host=host)
    atoms = potential.atoms
    assert type(potential).from_atoms(atoms) is potential is atoms.potential
    assert potential.set_from_atoms().atoms is atoms
    original = atoms.sites[0].atomic_type(0).potential.raw_value[0, 0]
    atoms.sites[0].atomic_type(0).potential.raw_value[0, 0] += 1

    other = type(potential).from_file(path, atoms=atoms, host=host)
    assert other.atoms is atoms and atoms.potential is potential
    assert atoms.sites[0].atomic_type(0).potential.raw_value[0, 0] == original
    assert other.update_atoms() is atoms
    unrelated = atoms.copy()
    assert other.update_atoms(unrelated) is unrelated
    assert other.atoms is atoms and unrelated.potential.atoms is unrelated
    other.read_from_file(path, atoms=atoms)
    assert other.atoms is atoms and atoms.potential is potential

    status = atoms.sprkkr_scf["SCFSTATUS"]
    out = io.StringIO()
    potential.save_to_file(out, restart_scf=True)
    restarted = Potential.from_string(out.getvalue(), atoms=False, host=host)
    assert restarted.SCF_INFO.SCFSTATUS() == "START"
    assert bool(len(restarted.POTENTIAL)) is not embedded
    assert potential.SCF_INFO.SCFSTATUS() == atoms.sprkkr_scf["SCFSTATUS"] == status
    assert atoms.sites[0].atomic_type(0).potential.raw_value[0, 0] == original

    atoms.sprkkr_reset_potential()
    assert potential.atoms is atoms
    assert atoms.sprkkr_scf["SCFSTATUS"] == "START"
    assert not potential.is_scf_converged() and not atoms.sprkkr_has_converged_data()
    assert len(potential.POTENTIAL) == 0
