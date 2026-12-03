"""Native SPR-KKR embedded-cluster potential and conversion to SPRKKRAtoms.

The host remains a separate POTFIL. START files contain the embedding, atomic
occupations, and initial moment directions, but not converged radial data.
"""

import numpy as np
from ase.units import Bohr

from .potential_base import Potential
from ..common.decorators import class_property
from .potentials import PeriodicPotential
from ..sprkkr.embedding import EMBEDDING_HOST, embedding_data, host_atoms, translation_basis
from ..sprkkr.io_data import WriteIoData


def _host_potential(atoms):
    host = atoms.info.get(EMBEDDING_HOST)
    if not isinstance(host, PeriodicPotential):
        raise ValueError("Creating a CLUPOT requires sprkkr_embedding_host to be a host Potential")
    return host


class EmbeddedPotential(Potential):
    """A native POTFIL_CLU and its mapping to an external host potential."""

    @class_property
    def potential_definition(cls):
        from .definitions.cluster import cluster_definition
        return cluster_definition

    def __init__(self, atoms=None, definition=None, set_from_atoms=True):
        self._host = None
        super().__init__(atoms, definition, set_from_atoms)

    @property
    def host(self):
        """The host Potential, retained by reference (not copied)."""
        return self._host

    @host.setter
    def host(self, value):
        if value is not None and not isinstance(value, PeriodicPotential):
            raise TypeError("An embedded potential requires a periodic host Potential")
        if value is not self._host:
            self._atoms = None
        self._host = value

    @Potential.atoms.setter
    def atoms(self, atoms):
        if atoms is not None:
            host = _host_potential(atoms)
            if self.host is not None and self.host is not host:
                raise ValueError("Embedded atoms belong to another host")
            self.host = host
        self._atoms = atoms

    def _can_update_atoms(self):
        return self.host is not None

    def _resolve_host(self, atoms, host):
        from os import PathLike
        supplied = None if atoms is None or atoms is False else atoms.info.get(EMBEDDING_HOST)
        if isinstance(host, (str, bytes, PathLike)) or hasattr(host, "read"):
            host = PeriodicPotential.from_file(host)
        if supplied is not None and host is not None and supplied is not host:
            raise ValueError("Embedded atoms belong to another host")
        self.host = host if host is not None else supplied if supplied is not None else self.host

    def host_geometry_warning(self, tolerance=1e-3):
        """Warn about an incompatible host using native informational Q coordinates.

        CLUPOT does not contain the host cell, so this is a heuristic, never
        an authoritative identity check. Coordinates are in units of host ALAT.
        """
        if self.host is None:
            return None
        from ..sprkkr.embedding_geometry import HostSite

        expected_dimension = str(self.LATTICE.SYSDIM())
        actual_dimension = str(self.host.LATTICE.SYSDIM())
        if expected_dimension != actual_dimension:
            return (
                f"CLUPOT expects a {expected_dimension} host, but the selected "
                f"potential is {actual_dimension}."
            )
        alat = float(self.host.LATTICE.ALAT()) * Bohr
        errors = []
        host_io = WriteIoData(self.host.atoms)
        try:
            rows = self.SITES.DATA()
            shifts = self.SHIFTS.DATA()
            for row, shift in zip(rows, shifts):
                point = HostSite(
                    host_io.site_number_to_index(int(row["IQ"])),
                    tuple(int(row[f"N5VEC{i}"]) for i in range(1, 6)),
                ).position(self.host)
                point += np.array([shift["DQX"], shift["DQY"], shift["DQZ"]]) * alat
                recorded = np.array([row["QX"], row["QY"], row["QZ"]]) * alat
                errors.append(float(np.linalg.norm(point - recorded)))
        except (ValueError, TypeError, IndexError, KeyError, AttributeError) as exc:
            return f"Unable to verify the host geometry: {exc}"
        if errors and max(errors) > tolerance:
            return (
                "The host geometry may not match this CLUPOT "
                f"(maximum site-position deviation {max(errors):.4g} Å)."
            )
        return None

    def _read_io_data(self):
        io_data = super()._read_io_data()
        io_data["meshes"] = self.host.MESH_INFORMATION.read_meshes()
        io_data["potential.type_offset"] = len(self.host.TYPES.DATA())
        return io_data

    def _prepare_write_io(self, atoms, io_data):
        host = _host_potential(atoms)
        if self.host is not None and self.host is not host:
            raise ValueError("Embedded atoms belong to another host")
        self.host = host
        reference = host_atoms(host)
        rows = embedding_data(atoms)
        if not len(rows) or len({tuple(row) for row in rows}) != len(rows):
            raise ValueError("Cluster must contain unique host-site translations")
        originals = rows[:, 0]
        if np.any((originals < 0) | (originals >= len(reference))):
            raise ValueError("Invalid host-site index")
        native_indices = WriteIoData(reference).site_numbers[originals] - 1
        if host.LATTICE.SYSDIM() == "2D":
            if np.any((native_indices < host.LATTICE.NQ_L()) |
                      (native_indices >= len(reference) - host.LATTICE.NQ_R())):
                raise ValueError("CLUPOT cannot embed a site in the semi-infinite bulk")
        alat = float(host.LATTICE.ALAT()) * Bohr
        if alat <= 0:
            raise ValueError("Invalid host ALAT")
        shifts = atoms.positions - reference.positions[originals] - rows[:, 1:] @ translation_basis(host)
        host_mesh_ids = host.OCCUPATION.DATA()["IMQ"][native_indices]
        status = atoms.sprkkr_scf.get("SCFSTATUS", "START")
        restart = io_data.get("potential.restart_scf", False)
        complete = io_data["potential.write_radial"]
        if status == "START":
            if io_data.has_electronic_data and not restart:
                raise ValueError("START CLUPOT cannot implicitly discard electronic data; request restart_scf")
            complete = False
        elif not complete and not restart:
            raise ValueError("Writing an iterating/converged CLUPOT requires complete radial data")
        io_data["potential.write_radial"] = complete
        io_data["potential.discard_radial"] = restart and not complete

        mesh_rows = []
        mesh_numbers = {}
        if complete:
            host_meshes = host.MESH_INFORMATION.read_meshes()
            candidates = {}
            for site, number in zip(atoms.sites, host_mesh_ids):
                candidates.setdefault(site.site_type.mesh, set()).add(int(number))
            new_meshes = {}
            for mesh, numbers in candidates.items():
                signature = mesh.signature
                if all(host_meshes[number].signature == signature for number in numbers):
                    number = min(numbers)
                else:
                    if signature not in new_meshes:
                        new_meshes[signature] = len(host_meshes) + len(mesh_rows) + 1
                        mesh_rows.append((new_meshes[signature], mesh))
                    number = new_meshes[signature]
                mesh_numbers[mesh] = number
        io_data.update({
            "lattice.alat": alat,
            "potential.type_offset": len(host.TYPES.DATA()),
            "potential.host_native_indices": native_indices,
            "potential.host_mesh_ids": host_mesh_ids,
            "potential.shifts": shifts,
            "potential.shifted": bool(np.any(np.linalg.norm(shifts, axis=1) > 1e-10)),
            "potential.mesh_numbers": mesh_numbers,
            "potential.mesh_rows": mesh_rows,
        })

    def _write_overrides(self, status):
        yield from super()._write_overrides(status)
        if status == "START":
            yield self.GLOBAL_SYSTEM_PARAMETER.NMCLU, len(self.SITES.DATA()) if self.SHIFTS.SHIFT() else 0
            if self.host is not None:
                occupations = self.OCCUPATION.DATA().copy()
                occupations["IMQCLU"] = self.host.OCCUPATION.DATA()["IMQ"][self.SITES.DATA()["IQ"] - 1]
                yield self.OCCUPATION.DATA, occupations


# Compatibility alias for the pre-refactoring embedded potential API.
ClusterPotential = EmbeddedPotential
