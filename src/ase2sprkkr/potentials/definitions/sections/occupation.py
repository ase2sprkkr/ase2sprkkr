from ...potential_definitions import PotSectionDefinition, PotValueDefinition
from ...potential_sections import PotentialSection

from ....common.grammar_types import Table, unsigned, Array, Sequence
from functools import partial
import numpy as np
from ....sprkkr.sites import Site
from ....sprkkr.spacegroup_info import SpacegroupInfo


class OccupationSection(PotentialSection):
    """Resolve native occupation references before loading atomic-type data."""

    def _set_from_atoms(self, atoms, io_data):
        cluster = self._definition.cluster
        meshes = io_data.mesh_numbers
        types = io_data.types.value_to_class_id
        refs = None if cluster else io_data.reference_systems.value_to_class_id
        rows = []
        for i, site in enumerate(atoms.sites[io_data.sites_order]):
            components = [(types[typ], concentration) for typ, concentration in site.occupation.items()]
            if not components:
                raise ValueError("Each site needs at least one atomic type")
            mesh = (int(io_data["potential.host_mesh_ids"][i])
                    if cluster and not io_data["potential.write_radial"]
                    else meshes[site.site_type.mesh])
            prefix = () if cluster else (refs[site.site_type.reference_system],)
            rows.append((*prefix, mesh, len(components), components))
        self.DATA = rows

    def _update_atoms(self, atoms, io_data):
        cluster = self._definition.cluster
        data = self.DATA()
        if len(data) != len(atoms):
            raise ValueError("OCCUPATION must contain one row per site")
        types, meshes = io_data["types"], io_data["meshes"]
        if cluster:
            root = self._container
            mesh_ids = data["IMQCLU"]
            if root.GLOBAL_SYSTEM_PARAMETER.NMCLU() == 0 or root.SCF_INFO.SCFSTATUS() == "START":
                mesh_ids = root.host.OCCUPATION.DATA()["IMQ"][root.SITES.DATA()["IQ"] - 1]
            unique = np.arange(len(data))
            sg_info = False
        else:
            mesh_ids = data["IMQ"]
            indexes = [tuple(row) for row in data]
            sg_info = SpacegroupInfo(atoms).recompute(init=True, atomic_kinds=indexes, update_info=False)
            unique = sg_info.dataset.equivalent_atoms if sg_info.dataset else np.arange(len(data))
        components = data["ITCLU CONC" if cluster else "ITOQ CONC"]
        tags = {}
        sites = []
        io_data.site_types = []
        for i, (kind, mesh_id, occupation) in enumerate(zip(unique, mesh_ids, components)):
            if kind not in tags:
                mesh = meshes.get(int(mesh_id))
                if mesh is None:
                    raise ValueError(f"Unknown native mesh {mesh_id}")
                if not occupation or any(not 1 <= int(number) <= len(types) for number, _ in occupation):
                    raise ValueError("Invalid native atomic type in OCCUPATION")
                values = [(types[int(number) - 1], fraction) for number, fraction in occupation]
                bound = {typ.mesh for typ, _ in values if typ.mesh is not None}
                if bound:
                    if len(bound) != 1 or next(iter(bound)).signature != mesh.signature:
                        raise ValueError("An atomic type is used with incompatible radial meshes")
                    mesh = next(iter(bound))
                for typ, _ in values:
                    if typ.mesh is None:
                        typ.mesh = mesh
                reference = None
                if not cluster:
                    number = int(data[i]["IREFQ"])
                    if not 1 <= number <= len(io_data["reference_systems"]):
                        raise ValueError(f"Unknown reference system {number}")
                    reference = io_data["reference_systems"][number - 1]
                site = Site.create(atoms, dict(values), reference, mesh)
                tags[kind] = site
                io_data.site_types.append(site.site_type)
            else:
                site = Site(tags[kind].site_type)
            sites.append(site)
        atoms.set_sites(np.asarray(sites), sg_info)
        atoms.arrays["spacegroup_kinds"] = unique
        atoms.info["occupancy"] = {str(kind): site.occupation.to_dict() for kind, site in tags.items()}


def occupation_count_matches(row, *, field):
    count, occupations = row[-2:]
    return count == len(occupations) or f"Number of occupations differs from {field}"


class OccupationSectionDefinition(PotSectionDefinition):
    result_class = OccupationSection

    def __init__(self, name="OCCUPATION", *, cluster=False, **kwargs):
        self.cluster = cluster
        columns = {} if cluster else {"IREFQ": unsigned}
        mesh, count, types = ("IMQCLU", "NOQCLU", "ITCLU CONC") if cluster else ("IMQ", "NOQ", "ITOQ CONC")
        columns.update({mesh: int, count: int, types: Array(Sequence(int, float), as_list=tuple)})
        table = Table(columns, numbering="IQCLU" if cluster else "IQ",
                      free_header=cluster,
                      row_condition=partial(occupation_count_matches, field=count))
        super().__init__(name, [PotValueDefinition("DATA", table)], has_hidden_members=True, **kwargs)

    def depends_on(self):
        return ["SITES", "REFERENCE SYSTEM", "MESH INFORMATION", "TYPES"]


section = OccupationSectionDefinition
