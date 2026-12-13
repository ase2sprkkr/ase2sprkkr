"""Single-contour positron annihilation momentum densities."""
from functools import partial
from ...common.grammar_types import flag
from ..input_parameters_definitions import InputParametersDefinition, InputValueDefinition as V
from ..task_definition import TaskDefinition
from .shared.file_manifests import TAU_DIR, momentum_density_files
from .shared.momentum import momentum_options, validate_momentum
from .sections import TASK, CONTROL, TAU, ENERGY, SITES, STRCONST, MODE, CPA


task = TaskDefinition(
    "POSANI", supports={"3d"}, experimental=True, executable="kkrgen", mpi=True,
    input_files=("{DATASET_ADSI}_pos_dat.pan", TAU_DIR),
    output_files=momentum_density_files("mpa", md2d_suffix="_pan2d.dat"),
)


def definition():
    energy = ENERGY(single_contour=True, ne=30, ime=0.01)
    energy["GRID"].fixed_value = 5
    energy["SPLITSS"].fixed_value = False
    members = [
        V("SPLITSS", flag, fixed_value=False, info="Separate single-site integration is not supported."),
        *momentum_options(),
    ]
    control = CONTROL("POSANI", add=[V("RDTAU", flag, fixed_value=True, is_always_added=True, info="Use existing electron TAU data.")])
    return InputParametersDefinition(
        "posani",
        [
            control,
            MODE(allowed_modes=("FREL",)),
            TAU(directory=True, bzint="POINTS", allowed_bzint=("POINTS",)),
            energy,
            SITES(),
            STRCONST(),
            CPA(),
            TASK("POSANI", add=members, validators=partial(validate_momentum, sqq_2d=False)),
        ],
        info="Positron annihilation momentum density and profiles",
        description="Periodic FREL workflow using electron potential, electron TAU data and DATASET_pos_dat.pan from POSANIPREP. Requires NQ=NT for safe scattering-path data reuse. "
                           "ONLY_CORE and USE_ZJOVZZ have not been verified. NONMAG is allowed. "
                           "The ZJ wavefunction convention is used even for FULLPOT."
    )
