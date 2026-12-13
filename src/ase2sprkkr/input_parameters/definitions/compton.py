"""FREL Compton momentum densities."""
from ...common.grammar_types import flag
from ..input_parameters_definitions import InputParametersDefinition, InputValueDefinition as V
from ..task_definition import TaskDefinition
from .shared.file_manifests import TAU_DIR, momentum_density_files
from .shared.momentum import momentum_options, validate_momentum
from .sections import TASK, CONTROL, TAU, ENERGY, SITES, STRCONST, MODE, CPA


task = TaskDefinition(
    "COMPTON", supports={"3d", "2d"}, experimental=True, executable="kkrgen", mpi=True,
    input_files=(TAU_DIR,),
    output_files=momentum_density_files("mcp", md2d_suffix="_mcp2d.dat", emd2d_suffix="_emd2d.dat"),
)


def definition():
    energy = ENERGY(allowed_grids=(5,), grid=[5, 5], ne=[30, 50], ime=0.01)
    # COMPTON initializes two energy contours even without SPLITSS.
    energy["SPLITSS"].fixed_value = True
    members = [
        V("SPLITSS", flag, False, info="Integrate single-site contributions on a separate contour. This flag controls the integration independently of ENERGY.SPLITSS."),
        *momentum_options(),
    ]
    return InputParametersDefinition(
        "compton",
        [
            CONTROL("COMPTON"),
            MODE(allowed_modes=("FREL",)),
            TAU(directory=True, bzint="POINTS", allowed_bzint=("POINTS",)),
            energy,
            SITES(),
            STRCONST(),
            CPA(),
            TASK("COMPTON", add=members, validators=validate_momentum),
        ],
        info="Compton momentum density and profiles",
        description="Periodic FREL workflow using an existing compatible TAU directory. "
                           "ONLY_CORE and USE_ZJOVZZ have not been verified. NONMAG is allowed. "
                           "The ZJ wavefunction convention is used even for FULLPOT."
    )
