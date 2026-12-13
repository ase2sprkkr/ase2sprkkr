"""Dirac-alpha current density from integrated Green functions, SPR-KKR 9.7."""
from ...common.warnings import DataValidityError, only_complete
from ..input_parameters_definitions import InputParametersDefinition
from ..task_definition import TaskDefinition
from ..task_file import TaskFile
from .sections import CONTROL, ENERGY, MODE, SITES, STRCONST, TASK, TAU


task = TaskDefinition(
    "JALF",
    supports={"3d", "2d"},
    experimental=True,
    executable="kkrgen",
    mpi=False,
    output_files=(TaskFile("{DATASET}_JALF.dat", scientific=True), "curdns1", "curdns2", "curdns3"),
)


@only_complete
def _validate_jalf(parameters):
    nl = parameters.SITES.NL()
    if nl is not None and max(nl) < 3:
        yield DataValidityError("JALF diagnostics access three channels of JDNST; NL must provide NLMAX>=3.")


def definition():
    return InputParametersDefinition(
        "jalf",
        [
            CONTROL("JALF"),
            MODE(allowed_modes=("FREL",)),
            TAU(),
            ENERGY(emax=None, ne=30, allowed_grids=(5, 11), single_contour=True),
            SITES(),
            STRCONST(),
            TASK("JALF"),
        ],
        validators=_validate_jalf,
        info="Valence current density from Dirac alpha matrices, with magnetic moment.",
        description="Requires a fully relativistic serial calculation."
    )
