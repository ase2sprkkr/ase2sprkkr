"""Serial periodic ASA Landau susceptibility (SPR-KKR SUSC_LANDAU)."""
from ...common.grammar_types import Integer, Real
from ..input_parameters_definitions import InputParametersDefinition, InputValueDefinition as V
from ..task_definition import TaskDefinition
from .sections import CONTROL, TAU, MODE, CPA, STRCONST, ENERGY, TASK, SITES, SCF_FULLPOT
from .shared.geometry import cluster_options


task = TaskDefinition(
    "CHILANDAU",
    supports={"3d"},
    experimental=True,
    executable="kkrchi",
    mpi=False,
)


def definition():
    return InputParametersDefinition(
        "chilandau",
        [
            CONTROL("CHILANDAU"),
            MODE(allowed_modes=("FREL",)),
            TAU(allowed_bzint=("POINTS",)),
            ENERGY(allowed_grids=(5,), single_contour=True, ne=30, ime=0.01),
            SITES(),
            STRCONST(),
            CPA(),
            SCF_FULLPOT(fixed=False),
            TASK("CHILANDAU", add=[
                *cluster_options(radius_type=Real(min=0)),
                V("PRINT", Integer(min=0), is_optional=True, info="Output verbosity."),
            ]),
        ],
        info="Landau orbital magnetic susceptibility",
        description="Serial periodic ASA FREL workflow; KMROT=0 required by native calculation. "
                    "MPI is unreliable in SPR-KKR 9.7. Converge both energy mesh and neighbour radius. "
                    "The output contains partial energy sums; use the final sum."
    )
