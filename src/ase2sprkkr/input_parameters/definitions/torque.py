"""Torque input-parameter definition."""

from ...common.grammar_types import SetOf
from ..input_parameters_definitions import InputParametersDefinition, InputValueDefinition as V
from ..task_definition import TaskDefinition
from .sections import TASK, CONTROL, TAU, ENERGY, SITES, STRCONST, MODE


task = TaskDefinition(
    "TORQUE",
    supports={"3d", "2d"},
    executable="kkrgen",
    mpi=True,
)


def definition():
    return InputParametersDefinition(
        "torque",
        [
            # TORQUE requires magnetic moments and spin/orbital matrices.
            CONTROL("TORQUE", fixed_nonmag=False),
            MODE(allowed_modes=("FREL", "SP-SREL")),
            TAU(),
            ENERGY(grid=8, ne=36, allowed_grids=range(12), single_contour=True),
            SITES(),
            STRCONST(),
            TASK("TORQUE", add=[
                V("THETAQ", SetOf(float, min_length=1), [90.0], info="Polar angles of the torque axis per site, in degrees."),
                V("PHIQ", SetOf(float, min_length=1), [90.0], info="Azimuthal angles of the torque axis per site, in degrees."),
            ]),
        ],
        info="TORQUE",
        description="Requires a potential with rotated moments (KMROT=1 or 2), with torque axes perpendicular to them. If fewer angles than sites are supplied, the last angle is used for the remaining sites.",
    )
