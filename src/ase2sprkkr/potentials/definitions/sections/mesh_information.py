from ...potential_definitions import PotSectionDefinition, PotValueDefinition
from ...potential_sections import UniqueListSection

from ....common.grammar_types import DefKeyword, Table, Array
from ....sprkkr.radial_meshes import ExponentialMesh

from ....sprkkr.io_data import ReadIoData, WriteIoData
from ....sprkkr.sprkkr_atoms import SPRKKRAtoms


class MeshInformationSection(UniqueListSection):
    _value_name = "meshes"
    _value_class = ExponentialMesh

    def write_meshes(self, meshes, *, cluster=False):
        meshes = list(meshes)
        self.DATA = [(number, *mesh.to_tuple()) if cluster else mesh.to_tuple()
                     for number, mesh in meshes] if meshes or not cluster else None
        fullpot = [(number, mesh.fullpot_tuple()) for number, mesh in meshes
                   if mesh.fullpot is not None]
        if fullpot and len(fullpot) != len(meshes):
            raise ValueError("FULLPOT mesh information missing for some meshes")
        self.FULLPOT = ([(number, *values) if cluster else values
                         for number, values in fullpot] if fullpot else None)

    def read_meshes(self, *, cluster=False):
        meshes = {}
        data = self.DATA()
        if data is not None:
            for number, row in enumerate(data, 1):
                values = tuple(row)
                if cluster:
                    number, *values = values
                if number in meshes:
                    raise ValueError(f"Duplicate mesh {number}")
                meshes[number] = ExponentialMesh(*values)
        fullpot = self.FULLPOT()
        if fullpot is not None:
            for number, row in enumerate(fullpot, 1):
                values = tuple(row)
                if cluster:
                    number, *values = values
                if number not in meshes:
                    raise ValueError(f"FULLPOT refers to unknown mesh {number}")
                meshes[number].set_fullpot(values)
        return meshes

    def _set_from_atoms(self, atoms: SPRKKRAtoms, write_io_data: WriteIoData):
        self.write_meshes(write_io_data.mesh_rows, cluster=self._definition.cluster)

    def _update_atoms(self, atoms: SPRKKRAtoms, read_io_data: ReadIoData):
        meshes = self.read_meshes(cluster=self._definition.cluster)
        previous = read_io_data.setdefault(self._value_name, {})
        if previous.keys() & meshes.keys():
            raise ValueError("Cluster mesh conflicts with a host mesh")
        previous.update(meshes)


def mesh_information_members(*, cluster=False):
    """Reuse radial mesh fields while respecting CLUPOT global mesh IDs."""
    V = PotValueDefinition
    radial_defaults = {
        "R(1)": 1e-6, "DX": 2e-2, "JRMT": 0,
        "RMT": 0.0, "JRWS": 721, "RWS": 0.0,
    }
    radial_columns = {name: type(default) for name, default in radial_defaults.items()}
    fullpot_columns = {
        "JRNS1": int, "JRCRI": int, "NPAN": int, "JRCUT": Array(int),
    }
    if cluster:
        data = Table({"IM": int, **radial_columns}, free_header=True)
        fullpot = Table({"IM": int, **fullpot_columns}, free_header=True)
    else:
        data = Table(radial_defaults, numbering="IM",
                     numbering_format=">5", format=">16")
        fullpot = Table(fullpot_columns, numbering="IM",
                        numbering_format=">5", format=">16")
    return [
        V("MESH-TYPE", DefKeyword("EXPONENTIAL")),
        V("DATA", data, **({
            "name_in_grammar": False, "is_required": False,
        } if cluster else {})),
        V("FULLPOT", fullpot, is_optional=True,
          **({"name_in_grammar": False} if cluster else {})),
    ]


class MeshInformationSectionDefinition(PotSectionDefinition):
    def __init__(self, name="MESH INFORMATION", *, cluster=False, **kwargs):
        self.cluster = cluster
        super().__init__(name, mesh_information_members(cluster=cluster),
                         has_hidden_members=True, **kwargs)

    result_class = MeshInformationSection


section = MeshInformationSectionDefinition
