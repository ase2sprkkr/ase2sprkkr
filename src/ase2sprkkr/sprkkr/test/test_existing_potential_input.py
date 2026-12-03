"""Existing POTFIL/CLUPOT sources must be stable and staged as one input."""

from pathlib import Path
from shutil import copyfile

import pytest

import ase2sprkkr
from ase2sprkkr import InputParameters
from ase2sprkkr.sprkkr.input_sources import (
    existing_potential_files,
    load_existing_potential_input,
)


@pytest.fixture
def embedded_potential_files(tmp_path):
    """Real independent periodic host and embedded cluster inputs."""
    examples = Path(ase2sprkkr.__file__).parent / "potentials" / "examples"
    host, cluster = tmp_path / "host.pot", tmp_path / "cluster.pot"
    copyfile(examples / "Fe3CoFe3.host.pot", host)
    copyfile(examples / "Fe3CoFe3.clu.pot", cluster)
    return host, cluster


def embedded_parameters(task="DOS"):
    params = InputParameters.for_task(task)
    params.CONTROL.CLUTYPE = "embedded"
    params.CONTROL.POTFIL = "host.pot"
    params.CONTROL.POTFIL_CLU = "cluster.pot"
    return params


def test_embedded_input_loads_and_declares_both_potentials(tmp_path, embedded_potential_files, monkeypatch):
    from ase2sprkkr.potentials.cluster_potentials import EmbeddedPotential
    from ase2sprkkr.potentials.potential_base import PotentialFileChanged
    from ase2sprkkr.input_parameters.task_file import TaskFile
    params = embedded_parameters()
    params.CONTROL.SFNFIL = "shape.dat"
    shape = tmp_path / "shape.dat"
    shape.write_text("existing shape input")
    assert set(existing_potential_files(params, tmp_path)) == {"POTFIL", "POTFIL_CLU", "SFNFIL"}
    source = load_existing_potential_input(params, tmp_path)

    assert tuple(path for path, _ in source.versions) == (tmp_path / "cluster.pot", tmp_path / "host.pot")
    assert all(version.is_current(path) for path, version in source.versions)
    assert source.parameters.CONTROL.POTFIL() == str(tmp_path / "host.pot")
    assert source.parameters.CONTROL.POTFIL_CLU() == str(tmp_path / "cluster.pot")
    assert params.CONTROL.POTFIL() == "host.pot"
    assert source.parameters.CONTROL.SFNFIL() == str(shape)
    inputs = source.parameters.input_files(tmp_path)
    assert all(isinstance(item, TaskFile) for item in inputs)
    assert str(tmp_path / "cluster.pot") in tuple(map(str, inputs))
    assert source.potential.atoms.embedding_host is not None

    host, cluster = embedded_potential_files
    parse = EmbeddedPotential.from_file
    replacement = host.with_suffix(".replacement")
    replacement.write_bytes(host.read_bytes())

    def parse_and_replace_host(*args, **kwargs):
        parsed = parse(*args, **kwargs)
        replacement.replace(host)  # Identical bytes, different filesystem identity.
        return parsed

    with monkeypatch.context() as patch:
        patch.setattr(EmbeddedPotential, "from_file", parse_and_replace_host)
        with pytest.raises(PotentialFileChanged, match="changed while it was being read"):
            load_existing_potential_input(params, tmp_path)
    host.write_text("overwritten")
    assert not source.versions[1][1].is_current(host)
    cluster.unlink()
    with pytest.raises(ValueError, match="POTFIL_CLU"):
        existing_potential_files(params, tmp_path)


def test_cluster_mode_must_match_structure(tmp_path):
    from ase import Atoms

    params = InputParameters.for_task("SCF")
    params.CONTROL.CLUTYPE = "embedded"
    with pytest.raises(ValueError, match="embedded atoms"):
        params.set_from_atoms(Atoms("Fe", cell=[2, 2, 2], pbc=True))


def test_existing_source_loading_is_not_task_applicability_validation(tmp_path, embedded_potential_files):
    """Reading a valid host/CLUPOT is distinct from launching a supported task."""
    from ase2sprkkr import SPRKKR

    parameters = embedded_parameters("CHILANDAU")

    source = load_existing_potential_input(parameters, tmp_path)
    assert source.potential.atoms.embedding_host is not None
    with pytest.raises(ValueError, match="embedded"):
        SPRKKR().prepare(
            atoms=source.potential.atoms, potential=False,
            input_parameters=source.parameters, directory=tmp_path,
            input_file="unsupported.inp", empty_spheres=False,
        )
    assert not (tmp_path / "unsupported.inp").exists()
