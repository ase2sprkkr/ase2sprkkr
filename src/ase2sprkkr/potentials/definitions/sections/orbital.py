"""Native orbital-polarization and Breit blocks shared by POTFIL and CLUPOT."""

import re

from ...potential_definitions import PotSectionDefinition, PotValueDefinition as V
from ...potential_sections import RepeatedPotentialSection
from ....common.configuration_definitions import BaseDefinition, SeparatorDefinition
from ....common.grammar_types import NumpyArray


def orbital_section(scf, *, cluster=False):
    mode = scf.ORBPOL() or ""
    if mode.startswith("BROOKS"):
        return "VECTOR-POTENTIAL"
    if not cluster and scf.BREITINT():
        return "VECPOT-BREITINT"
    if mode.startswith("DMFT"):
        return "SELF-ENERGY"
    return None


class OrbitalPotentialSection(RepeatedPotentialSection):
    def _depends_on(self):
        return ["TYPES", "OCCUPATION"]

    def read_data(self, typ, block):
        if self.name != "VECPOT-BREITINT":
            typ.lopt = block.LOPT()
        if self.name == "VECTOR-POTENTIAL":
            data = block.DATA()
            typ.vector_potential = data if typ.lopt > 0 else None
            if typ.lopt > 0 and typ.vector_potential is None:
                raise ValueError("Missing Brooks vector potential")
        elif self.name == "VECPOT-BREITINT":
            typ.breit_potential = block.DATA().reshape(3, -1, typ.mesh.jrws)

    def write_data(self, typ, block, index):
        block.TYPE = index
        if self.name == "VECPOT-BREITINT":
            if typ.breit_potential is None:
                raise ValueError("Missing Breit vector potential")
            data = typ.breit_potential.raw_value
            if data.ndim != 3 or data.shape[0] != 3 or data.shape[-1] != typ.mesh.jrws:
                raise ValueError("Invalid Breit radial array shape")
            block.DATA = data
        else:
            block.LOPT = typ.lopt if typ.lopt is not None else 0
            if self.name == "VECTOR-POTENTIAL" and block.LOPT() > 0:
                radial = typ.vector_potential
                if radial is None or radial.raw_value.shape != (2, typ.mesh.jrws):
                    raise ValueError("Missing or invalid Brooks vector potential")
                block.DATA = radial.raw_value

    def _set_from_atoms(self, atoms, io_data):
        if io_data["potential.write_radial"] and self.name == orbital_section(self._container.SCF_INFO, cluster=self._definition.cluster):
            self.write_types(io_data.types, io_data.get("potential.type_offset", 0))
        else:
            self.clear()


class OrbitalPotentialSectionDefinition(PotSectionDefinition):
    repeated_class = OrbitalPotentialSection

    def __init__(self, name, *, cluster=False, **kwargs):
        self.cluster = cluster
        members = [V("TYPE", int)]
        if name != "VECPOT-BREITINT":
            members.append(V("LOPT", int))
        if name != "SELF-ENERGY":
            members.append(V("DATA", NumpyArray(
                dtype=float, trivial_parsing=True, items_per_line=5, separate_rows=True,
                shape=(2, -1) if name == "VECTOR-POTENTIAL" else None,
                ends_with=re.compile(r"\n?={79}"), item_format="%22.14E", written_delimiter="",
            ), name_in_grammar=False, is_optional=name == "VECTOR-POTENTIAL"))
        members.append(SeparatorDefinition("=", length=79))
        super().__init__(name, members, has_hidden_members=True,
                         is_repeated=BaseDefinition.Repeated.LIST_SECTION,
                         is_optional=True, mandatory=False, **kwargs)


section = OrbitalPotentialSectionDefinition
