"""Native CORE STATES blocks in POTFIL and CLUPOT."""

import numpy as np

from ...potential_definitions import PotSectionDefinition, PotValueDefinition as V
from ...potential_sections import RepeatedPotentialSection
from ....common.configuration_definitions import BaseDefinition, SeparatorDefinition
from ....common.grammar_types import Integer, Table


class CoreStatesSection(RepeatedPotentialSection):
    def read_data(self, typ, block):
        count, data = block.NCORE(), block.DATA()
        if count == 0 and data is None:
            typ.core_states = ()
            return
        if data is None or count <= 0 or len(data) not in (count, 2 * count):
            raise ValueError("NCORE does not match the number of core states")
        # Native records are spin-major; AtomicType stores level-major data.
        channels = data.reshape(-1, count)
        if not np.all(channels["L"] == channels["L"][0]):
            raise ValueError("Inconsistent L across spin channels")
        typ.core_states = zip(channels["L"][0], channels["ECORE"].T)

    def write_data(self, typ, block, number):
        states = typ.core_states
        block.TYPE = number
        block.NCORE = len(states)
        if states:
            block.DATA = [(l, energies[spin]) for spin in range(len(states[0][1]))
                          for l, energies in states]

    def _check_spin_counts(self, types):
        counts = {len(typ.core_states[0][1]) for typ in types if typ.core_states}
        root = self._container
        globals_ = (root.host.GLOBAL_SYSTEM_PARAMETER if self._definition.cluster and root.host is not None
                    else root.GLOBAL_SYSTEM_PARAMETER)
        if "NSPIN" in globals_ and globals_.NSPIN() is not None:
            counts.add(globals_.NSPIN())
        if len(counts) > 1:
            raise ValueError("Inconsistent CORE STATES spin channel count")

    def read_types(self, types, offset=0):
        super().read_types(types, offset)
        self._check_spin_counts(types)

    def write_types(self, types, offset=0):
        self._check_spin_counts(types.iter_unique())
        super().write_types(types, offset, include=lambda typ: typ.core_states is not None)

    def _set_from_atoms(self, atoms, io_data):
        if not self._definition.cluster or io_data["potential.write_radial"]:
            self.write_types(io_data.types, io_data.get("potential.type_offset", 0))
        else:
            self.clear()


class CoreStatesSectionDefinition(PotSectionDefinition):
    repeated_class = CoreStatesSection

    def __init__(self, name="CORE STATES", *, cluster=False, **kwargs):
        self.cluster = cluster
        super().__init__(
            name,
            [
                V("TYPE", Integer(min=1)),
                V("NCORE", Integer(min=0)),
                V("DATA", Table({"L": Integer(min=0), "ECORE": float},
                                format=(">5", ">22.14E"), named_result=True),
                  is_optional=True, name_in_grammar=False),
                SeparatorDefinition("=", length=79),
            ],
            is_repeated=BaseDefinition.Repeated.LIST_SECTION,
            repeated_count=(0, None),
            has_hidden_members=True,
            is_optional=True, mandatory=False, **kwargs,
        )


section = CoreStatesSectionDefinition
