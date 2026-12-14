"""Native serial core-level photoemission spectra from KKRSPEC."""

from math import prod

import numpy as np

from ..result_files import CommonResultFile
from ..result_files_definitions import (
    ResultFileDefinition,
    ResultFileValueDefinition as V,
    create_result_file_definition,
)
from ...common.grammar_types import Integer, NumpyArray, Prefixed
from ...common.generated_configuration_definitions import GeneratedValueDefinition as GV, NumpyViewDefinition as NV
from ...common.configuration_definitions import switch


MESH_SHAPE = ("NE", "NP", "NT")


def _as_records(_type, data):
    return np.atleast_2d(data)


def _mode(section, key=None):
    nt, np_ = section.NT(), section.NP()
    if nt is not None and np_ is not None:
        return "energy" if nt == np_ == 1 else "angles"


class CLPESDefinition(ResultFileDefinition):
    result_class = CommonResultFile

    @property
    def extension(self):
        return "spc"

    def parse_return(self, val, return_value_only=True):
        values = super().parse_return(val, return_value_only)
        # SPEC_CLPES writes one record per (energy, phi, theta), in that order.
        # Check the actual record shape, not just the number of scalar values.
        if all(name in values for name in (*MESH_SHAPE, "RAW_DATA")):
            ne, np_, nt = (values[name] for name in MESH_SHAPE)
            expected = (prod((ne, np_, nt)), 5 if nt == np_ == 1 else 7)
            actual = values["RAW_DATA"].shape
            if min(ne, np_, nt) < 1 or actual != expected:
                raise ValueError(f"CLPES SPC data has shape {actual}, expected {expected} for NE={ne}, NP={np_}, NT={nt}")
        return values


definition = create_result_file_definition(
    "CLPES",
    [
        V("NT", Integer(min=1)),
        V("NP", Integer(min=1)),
        # SPEC_RSLAB shares ARPES comments, which do not describe CLPES records.
        V("COMMENT", Prefixed("#"), name_in_grammar=False),
        V("RAW_DATA", NumpyArray(float, trivial_parsing=True, after_convert=_as_records),
          name_in_grammar=False),
        GV("MODE", _mode),
        NV("ENERGY", "RAW_DATA", (slice(None), 0), shape=MESH_SHAPE, info="Initial-state energy relative to EF (eV)"),
        *switch("MODE", {
            "energy": [],
            "angles": [
                NV("THETA", "RAW_DATA", (slice(None), 1), shape=MESH_SHAPE, info="Photoelectron polar angle (degrees)"),
                NV("PHI", "RAW_DATA", (slice(None), 2), shape=MESH_SHAPE, info="Photoelectron azimuth (degrees)"),
            ],
        }),
        # The four intensity/polarization columns are last in both formats.
        NV("TOTAL", "RAW_DATA", (slice(None), -4), shape=MESH_SHAPE, info="Mean spin intensity (UP + DOWN)/2"),
        NV("UP", "RAW_DATA", (slice(None), -3), shape=MESH_SHAPE, info="Spin up intensity"),
        NV("DOWN", "RAW_DATA", (slice(None), -2), shape=MESH_SHAPE, info="Spin down intensity"),
        NV("POLARIZATION", "RAW_DATA", (slice(None), -1), shape=MESH_SHAPE, info="Spin polarization"),
    ],
    name="CLPES_SPC",
    cls=CLPESDefinition,
    info="Serial KKRSPEC core-level photoemission spectrum, with optional polar and azimuthal angles.",
)
