"""
Scf info section contains configuration options used in computation
"""

from ...potential_definitions import PotSectionDefinition, PotValueDefinition
from ...potential_sections import PotentialSection

from ....common.grammar_types import DefKeyword, Array, real_with_inf, line_string


class ScfInfoSection(PotentialSection):
    """Native serialization of the structure's global SCF information."""

    def _depends_on(self):
        return ["SITES"]

    def _update_atoms(self, atoms, read_io_data):
        state = atoms.sprkkr_scf
        for name in self.items():
            state.pop(name, None)
        state.update(self.as_dict(only_changed=False, copy=True))

    def _set_from_atoms(self, atoms, write_io_data):
        state = atoms.sprkkr_scf
        values = dict.fromkeys(self.items())
        values.update({name: value for name, value in state.items()
                       if name not in ("IREL", "NSPIN")})
        self.set(values, unknown="add")


def scf_info_members(*, cluster=False):
    """Shared POTFIL/CLUPOT SCF fields, retaining native order and types."""
    V = PotValueDefinition
    fields = [
        V("INFO", line_string, "Initial embedded cluster" if cluster else "NONE"),
        (V("SCFSTATUS", DefKeyword("START", "ITERATING", "CONVERGED", trim=True)) if cluster else
         V("SCFSTATUS", DefKeyword(
             "START", "CONVERGED", "ITR-BULK", "ITR-R-BULK",
             "ITR-L-BULK", "ITR-I-ZONE", "ITR",
         ))),
        V("FULLPOT", False),
    ]
    fields.append(V("SPHERCELL", False, is_optional=True))
    if not cluster:
        fields.append(V("FINNUC", False, is_optional=True))
    fields.extend([
        V("BREITINT", False),
        V(("NONMAG", "NOMAG"), False),
        V("ORBPOL", str, "NONE"),
        V("EXTFIELD", False),
        V("BLCOUPL", False),
        V("BEXT", 0.0),
        V("SEMICORE", False),
        V("LLOYD", False),
        V("NE", Array(int), [32] if cluster else None, is_optional=not cluster),
        V("IBZINT", int, 2 if cluster else None, is_optional=not cluster),
        V("NKTAB", int, 100 if cluster else None, is_optional=not cluster),
    ])
    if not cluster:
        fields.append(V("TETDEPPOT", False, is_optional=True))
    fields.extend([
        V("XC-POT", str, "VWN" if cluster else None, is_optional=not cluster),
        V("SCF-ALG", str, "BROYDEN" if cluster else None, is_optional=not cluster),
        V("SCF-ITER", 0, is_optional=not cluster),
        V("SCF-MIX", 0.2, is_optional=not cluster),
        V("SCF-TOL", 1e-5, is_optional=not cluster),
        V("RMSAVV", real_with_inf, 999999.0, is_optional=not cluster),
        V("RMSAVB", real_with_inf, 999999.0, is_optional=not cluster),
        V("EF", real_with_inf, 0.0 if cluster else 999999.0, is_optional=not cluster),
        V("VMTZ", real_with_inf, 0.7, is_optional=not cluster),
    ])
    if not cluster:
        fields.append(V("EWORK", real_with_inf, is_optional=True))
    return fields


def initial_cluster_scf(host_state):
    """Initialize an independent cluster's SCF state from schema defaults and the host."""
    from copy import deepcopy
    from ..cluster import cluster_definition

    reset = {"INFO", "SCFSTATUS", "SCF-ITER", "RMSAVV", "RMSAVB"}
    values = {}
    for name, definition in cluster_definition["SCF-INFO"].values.items():
        value = definition.default_value
        if name not in reset and host_state.get(name) is not None:
            value = host_state[name]
        if value is not None:
            values[name] = deepcopy(value)
    return values


class ScfInfoSectionDefinition(PotSectionDefinition):
    # Native and regenerated POTFIL can place FINNUC in different positions.
    force_order = False

    def __init__(self, name="SCF-INFO", *, cluster=False, **kwargs):
        super().__init__(name, scf_info_members(cluster=cluster), has_hidden_members=True, **kwargs)

    result_class = ScfInfoSection


section = ScfInfoSectionDefinition
