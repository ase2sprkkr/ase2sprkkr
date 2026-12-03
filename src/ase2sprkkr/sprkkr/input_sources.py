"""Resolve existing native SPR-KKR input sources before launching a calculation.

InputParameters owns the native settings, Potential owns parsing and structure,
and this boundary binds both to concrete versioned files. File staging and
calculation-file generation belong to the runner and preparation respectively.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from kkrunner.files import FileVersion

from ..common.file_utils import calculation_path
from ..input_parameters.input_parameters import InputParameters
from ..potentials.potentials import PeriodicPotential, Potential
from ..potentials.potential_base import require_unchanged_potential
from ..potentials.cluster_potentials import EmbeddedPotential


@dataclass(frozen=True)
class ExistingPotentialInput:
    """Parsed native input; versions contain the primary source followed by dependencies."""

    potential: Potential
    parameters: InputParameters
    versions: tuple[tuple[Path, FileVersion], ...]


def existing_potential_files(parameters, directory):
    """Resolve native potential paths and an optional existing shape input."""
    control = parameters.CONTROL
    names = ["POTFIL"]
    if parameters.cluster_type == "embedded":
        names.append("POTFIL_CLU")
    elif "POTFIL_CLU" in control and control.POTFIL_CLU():
        raise ValueError("CONTROL.POTFIL_CLU requires CONTROL.CLUTYPE=embedded")

    directory = Path(directory).expanduser()
    files = {}
    for name in names:
        value = control[name]()
        if not value:
            raise ValueError(f"Set CONTROL.{name} to an existing file.")
        path = Path(calculation_path(value, directory))
        if not path.is_file():
            raise ValueError(f"File for CONTROL.{name} does not exist: {path}")
        files[name] = path

    # The shape function can also be produced by full-potential SCF. It is
    # not a source of the structure; task cache/input declarations own it.
    if control.SFNFIL.is_set():
        shape = Path(calculation_path(control.SFNFIL(), directory))
        if shape.is_file():
            files["SFNFIL"] = shape
    return files


def load_existing_potential_input(parameters, directory):
    """Read a native potential once and retain immutable input-file identities.

    The resulting versions must be compared to KKRunner's staged manifest
    immediately before submission. Never reinterpret the source files then.
    """
    files = existing_potential_files(parameters, directory)
    host_path, cluster_path = files["POTFIL"], files.get("POTFIL_CLU")
    paths = (cluster_path, host_path) if cluster_path else (host_path,)
    versions = tuple((path, FileVersion.capture(path, strict=True)) for path in paths)

    potential = PeriodicPotential.from_file(host_path)
    if cluster_path:
        if not potential.is_scf_converged():
            raise ValueError("Converge the host potential before running an embedded calculation.")
        potential = EmbeddedPotential.from_file(cluster_path, host=potential)

    prepared = parameters.copy(copy_values=True)
    for name, path in files.items():
        prepared.CONTROL[name].set(str(path))
    atoms = potential.atoms
    if not prepared.CONTROL.DATASET.is_set():
        prepared.CONTROL.DATASET = atoms.get_chemical_formula(empirical=True)
    for path, version in versions:
        require_unchanged_potential(path, version.fingerprint)
    return ExistingPotentialInput(potential, prepared, versions)
