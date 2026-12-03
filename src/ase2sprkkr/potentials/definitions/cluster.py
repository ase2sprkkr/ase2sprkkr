"""Grammar for native SPR-KKR embedded-cluster potential files.

The format follows CLUPOTRD/CLUPOTWR in the SPR-KKR sources.  In particular,
cluster site/type numbers and host site numbers are *different* namespaces.
A cluster potential is not a periodic potential with extra atomic sites.
"""

from ...common.grammar_types import Keyword, LineString, Table, line_string
from ..potential_definitions import (
    PotSectionDefinition,
    PotValueDefinition as V,
    PotentialDefinition,
    Separator,
)
from ..cluster_potentials import EmbeddedPotential
from ..potential_sections import PotentialSection
from ..potential_definitions import ASEArraySectionDefinition
from ...sprkkr.embedding import EMBEDDING_ARRAY, EMBEDDING_HOST, embedding_data, translation_basis
from ...sprkkr.io_data import WriteIoData
from ...sprkkr.sprkkr_atoms import SPRKKRAtoms
import numpy as np
from ase.units import Bohr
from .sections import ChargeSectionDefinition, PotentialSectionDefinition, TypesSectionDefinition, MomentsSectionDefinition
from .sections.scf_info import ScfInfoSectionDefinition
from .sections.global_system_parameter import GlobalSystemParameterDefinition
from .sections.core_states import CoreStatesSectionDefinition
from .sections.orbital import OrbitalPotentialSectionDefinition
from .sections.mesh_information import MeshInformationSectionDefinition
from .sections.occupation import OccupationSectionDefinition


def _has_table_rows(root, section_name):
    """Suppress absent optional native tables, including their default headers.

    The section defaults (e.g. MESH-TYPE EXPONENTIAL) alone do not
    constitute a valid native section: the parser requires at least one row.
    """
    data = getattr(root, section_name).DATA()
    return data is not None and len(data) > 0


def _write_electronic(container):
    return container._get_root_container().SCF_INFO.SCFSTATUS() != "START"


class ClusterLatticeSection(PotentialSection):
    def _set_from_atoms(self, atoms, io_data):
        host = self._container.host
        self.SYSDIM = host.LATTICE.SYSDIM()
        if self.SYSTYPE() is None:
            self.SYSTYPE = host.LATTICE.SYSTYPE()


class ClusterSitesSection(PotentialSection):
    def _set_from_atoms(self, atoms, io_data):
        rows = embedding_data(atoms)
        native = io_data["potential.host_native_indices"]
        self.DATA = [(*map(int, row[1:]), int(number) + 1, *position)
                     for row, number, position in zip(rows, native, atoms.positions / io_data["lattice.alat"])]

    def _update_atoms(self, atoms, io_data):
        host = self._container.host
        reference = host.atoms
        data = self.DATA()
        native = np.asarray(data["IQ"], dtype=int)
        if np.any((native < 1) | (native > len(reference))):
            raise ValueError("Invalid host-site index")
        if host.LATTICE.SYSDIM() == "2D" and np.any(
            (native <= host.LATTICE.NQ_L()) | (native > len(reference) - host.LATTICE.NQ_R())
        ):
            raise ValueError("CLUPOT cannot embed a site in the semi-infinite bulk")
        host_io = WriteIoData(reference)
        originals = [host_io.site_number_to_index(number) for number in native]
        rows = np.column_stack([originals, *[data[f"N5VEC{i}"] for i in range(1, 6)]])
        if not len(rows) or len({tuple(row) for row in rows}) != len(rows):
            raise ValueError("Cluster must contain unique host-site translations")
        positions = reference.positions[originals] + rows[:, 1:] @ translation_basis(host)
        if atoms is None or len(atoms) != len(rows):
            atoms = SPRKKRAtoms(positions=positions, cell=reference.cell, pbc=False,
                                symmetry=False, potential=self._container)
        else:
            atoms.set_cell(reference.cell)
            atoms.set_pbc(False)
            atoms.set_positions(positions)
        atoms.info[EMBEDDING_HOST] = host
        atoms.set_array(EMBEDDING_ARRAY, rows.astype(int))
        return atoms


class ClusterShiftsSection(PotentialSection):
    def _depends_on(self):
        return ["SITES"]

    def _set_from_atoms(self, atoms, io_data):
        shifts = io_data["potential.shifts"]
        self.SHIFT = io_data["potential.shifted"]
        self.DATA = list(map(tuple, shifts / io_data["lattice.alat"]))

    def _update_atoms(self, atoms, io_data):
        data = self.DATA()
        if len(data) != len(atoms):
            raise ValueError("SHIFTS must contain one row per cluster site")
        shifts = np.column_stack([data[name] for name in ("DQX", "DQY", "DQZ")])
        atoms.positions += shifts * self._container.host.LATTICE.ALAT() * Bohr


class ClusterMagnetisationSection(PotentialSection):
    def _depends_on(self):
        return ["OCCUPATION"]

    def _set_from_atoms(self, atoms, io_data):
        offset = len(self._container.host.atoms)
        self.DATA = [(offset + i, *site.magnetisation) for i, site in enumerate(atoms.sites, 1)]

    def _update_atoms(self, atoms, io_data):
        data = self.DATA()
        if len(data) != len(atoms):
            raise ValueError("MAGNETISATION DIRECTION must contain one row per cluster site")
        # CLUPOTRD reads the printed global IQ into IDUMMY, in row order.
        for site, row in zip(atoms.sites, data):
            site.magnetisation = np.array((row["QMTET"], row["QMPHI"]))


class ClusterPotentialDefinition(PotentialDefinition):
    """Definition of the separate POTFIL_CLU format."""

    result_class = EmbeddedPotential
    configuration_type_name = "CLUSTER POTENTIAL FILE"

    def _generic_info(self):
        return "Definition of the SPR-KKR embedded-cluster potential format"


def _definition():
    sections = []

    def section(name, values=None, *, cls=PotSectionDefinition, **kwargs):
        result = cls(name, *([values] if values is not None else []), **kwargs)
        sections.append(result)
        return result

    # The cluster header has neither PACKAGE nor FORMAT, unlike POTFIL.
    section(
        "HEADER",
        [
            Separator(),
            V("HEADER", line_string, "SPR-KKR cluster dataset created by ASE2SPRKKR"),
            Separator(),
            V("TITLE", line_string, "Embedded cluster"),
            V("SYSTEM", line_string, "Embedded cluster in a host potential"),
        ],
        name_in_grammar=False,
    )
    section(
        "GLOBAL SYSTEM PARAMETER",
        cls=GlobalSystemParameterDefinition,
        cluster=True,
    )

    # Share the periodic SCF fields with native CLUPOT-specific overrides.
    section("SCF-INFO", cls=ScfInfoSectionDefinition, cluster=True)

    # The cluster file contains only the dimensionality/type of the
    # lattice.  All lattice vectors belong to the separate host POTFIL.
    section(
        "LATTICE",
        [
            V("SYSDIM", Keyword("3D", "2D", trim=True)),
            V("SYSTYPE", Keyword("BULK", "LIV", "LIR", "EMBEDDED-CLUSTER", trim=True)),
        ],
        result_class=ClusterLatticeSection,
        has_hidden_members=True,
    )

    # N5VEC(1:5) identifies a lattice translation, IQ is the host basis
    # index, and (QX,QY,QZ) are printed for information only.  The
    # translations, IQ and optional shifts are the authoritative geometry.
    section(
        "SITES",
        [
            V("DESCRIPTION", line_string, "positions of cluster sites", name_in_grammar=False),
            V(
                "DATA",
                Table(
                    {
                        "N5VEC1": int,
                        "N5VEC2": int,
                        "N5VEC3": int,
                        "N5VEC4": int,
                        "N5VEC5": int,
                        "IQ": int,
                        "QX": float,
                        "QY": float,
                        "QZ": float,
                    },
                    numbering="IQCLU",
                    free_header=True,
                ),
                name_in_grammar=False,
            ),
        ],
        result_class=ClusterSitesSection,
        has_hidden_members=True,
    )
    section(
        "SHIFTS",
        [
            V(
                "DESCRIPTION",
                line_string,
                "shift from original lattice site positions",
                name_in_grammar=False,
            ),
            V("SHIFT", False, is_optional=True),
            V(
                "DATA",
                Table({"DQX": float, "DQY": float, "DQZ": float},
                      numbering="IQCLU", free_header=True, named_result=True),
                name_in_grammar=False,
            ),
        ],
        result_class=ClusterShiftsSection,
        has_hidden_members=True,
    )
    section(
        "FORCES",
        [
            V("DESCRIPTION", line_string, "forces acting on the cluster atoms", name_in_grammar=False),
            V(
                "DATA",
                Table({"FQX": float, "FQY": float, "FQZ": float},
                      numbering="IQCLU", free_header=True, named_result=False),
                name_in_grammar=False,
                is_required=False,
            ),
        ],
        cls=ASEArraySectionDefinition, array_name="sprkkr_forces",
        has_hidden_members=True,
        is_optional=True,
        write_condition=lambda root: _has_table_rows(root, "FORCES"),
    )
    section("OCCUPATION", cls=OccupationSectionDefinition, cluster=True)
    # CLUPOTWR prints GLOBAL indices (NQHOST + IQCLU), not 1..NQCLU.
    section(
        "MAGNETISATION DIRECTION",
        [
            V("DESCRIPTION",
              LineString(condition=lambda value: value.upper().split() != ["IQ", "QMTET", "QMPHI"]),
              "Initial cluster magnetisation directions",
              name_in_grammar=False, is_optional=True,
              write_condition=lambda option: option._get_root_container().SCF_INFO.SCFSTATUS() == "START"),
            V(
                "DATA",
                Table(
                    {"IQ": int, "QMTET": float, "QMPHI": float},
                ),
                name_in_grammar=False,
            ),
        ],
        result_class=ClusterMagnetisationSection,
        has_hidden_members=True,
    )

    # Native global mesh IDs, including possible references to host meshes.
    section(
        "MESH INFORMATION",
        cls=MeshInformationSectionDefinition,
        cluster=True,
        is_optional=True,
        mandatory=False,
        write_condition=lambda root: _write_electronic(root) and _has_table_rows(root, "MESH_INFORMATION"),
    )

    # TYPES are locally numbered ITCLU = 1..NTCLU, while TYPE entries in
    # radial sections carry the global identifier NTHOST + ITCLU.
    section("TYPES", cls=TypesSectionDefinition)
    section("POTENTIAL", cls=PotentialSectionDefinition, cluster=True, mandatory=False, write_condition=_write_electronic)
    section("CHARGE", cls=ChargeSectionDefinition, cluster=True, mandatory=False, write_condition=_write_electronic)
    section("MOMENTS", cls=MomentsSectionDefinition, cluster=True, mandatory=False, write_condition=_write_electronic)

    # CLUPOTWR emits optional Brooks orbital-polarization and DMFT blocks.
    for name in ("VECTOR-POTENTIAL", "SELF-ENERGY"):
        section(name, cls=OrbitalPotentialSectionDefinition, cluster=True, write_condition=_write_electronic)
    section("CORE STATES", cls=CoreStatesSectionDefinition, cluster=True, write_condition=_write_electronic)

    return ClusterPotentialDefinition(sections)


cluster_definition = _definition()
"""Native CLUPOTRD/CLUPOTWR embedded-cluster potential grammar."""
