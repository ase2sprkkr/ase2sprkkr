"""Prepare the s-like positron state used by POSANI."""
from ..input_parameters_definitions import InputParametersDefinition, InputValueDefinition as V
from ..task_definition import TaskDefinition
from .sections import TASK, CONTROL, TAU, ENERGY, SITES, STRCONST, MODE, CPA, SCF_FULLPOT
from .shared.positron import POSVC


task = TaskDefinition(
    "POSANIPREP",
    supports={"3d"},
    experimental=True,
    executable="kkrgen",
    mpi=False,
    output_files=("{DATASET_ADSI}_pos_dat.pan",),
)


def definition():
    energy = ENERGY(
        emin=False, emax=False, single_contour=True,
        add=[
            V("EMIN", float, is_required=True,
              info="Absolute energy at the bottom of the positron band (Ry)."),
        ],
    )
    energy["GRID"].fixed_value = 0
    energy["NE"].fixed_value = 1
    return InputParametersDefinition(
        "posaniprep",
        [
            CONTROL("POSANIPREP"),
            MODE(allowed_modes=("FREL",)),
            TAU(bzint="POINTS", allowed_bzint=("POINTS",)),
            energy,
            SITES(),
            STRCONST(),
            CPA(),
            SCF_FULLPOT(fixed=False),
            TASK("POSANIPREP", add=[POSVC()]),
        ],
        info="Prepare positron wavefunction and scattering data for POSANI",
        description="Periodic 3D ASA FREL preparation at a user-chosen energy near the positron band bottom. "
                    "Uses an electronic potential and writes DATASET_pos_dat.pan. Only the s_1/2 positron state is retained. "
                    "Requires KMROT=0 and NQ=NT to export the positron state; remove any existing DATASET_positron.rho before preparation to force recalculation."
    )
