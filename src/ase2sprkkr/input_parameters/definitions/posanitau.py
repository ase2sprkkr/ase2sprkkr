"""Integrate positron density and calculate the annihilation lifetime."""
from ..input_parameters_definitions import InputParametersDefinition, InputValueDefinition as V
from ..task_definition import TaskDefinition
from .sections import TASK, CONTROL, TAU, ENERGY, SITES, STRCONST, MODE, CPA, SCF_FULLPOT
from .shared.positron import POSVC


task = TaskDefinition(
    "POSANITAU",
    supports={"3d"},
    experimental=True,
    executable="kkrgen",
    mpi=False,
    cache_files=("{DATASET_ADSI}_positron.rho",),
)


def definition():
    return InputParametersDefinition(
        "posanitau",
        [
            CONTROL("POSANITAU"),
            MODE(allowed_modes=("FREL",)),
            TAU(bzint="POINTS", allowed_bzint=("POINTS",)),
            ENERGY(emin=False, emax=False, allowed_grids=(5,), single_contour=True,
                   ne=30, ime=0.01, add=[
                       V("EMIN", float, is_required=True, info="Lower positron integration bound (Ry)."),
                       V("EMAX", float, is_required=True, info="Upper positron integration bound (Ry)."),
                   ]),
            SITES(),
            STRCONST(),
            CPA(),
            SCF_FULLPOT(fixed=False),
            TASK("POSANITAU", add=[POSVC()]),
        ],
        info="Positron annihilation rate and lifetime",
        description="Periodic 3D ASA FREL lifetime from integrated positron density. "
                    "Uses an electronic potential and may reuse DATASET_positron.rho. "
                    "Integration bounds need physical verification. Lifetime enhancement is fixed independently of POSVC."
    )
