"""Appearance potential spectroscopy from an existing DOS."""
from ...common.configuration_expressions import Greater, GreaterEqual, WarnIf
from ...common.grammar_types import Integer
from ...sprkkr.sprkkr_grammar_types import CoreShell
from ..input_parameters_definitions import InputParametersDefinition, InputValueDefinition as V
from ..task_definition import TaskDefinition
from ..task_file import TaskFile
from .shared.file_manifests import nr_spectroscopy_files
from .shared.xray import warn_nr_mode
from .sections import CONTROL, ENERGY, MODE, SITES, STRCONST, TASK, TAU


task = TaskDefinition(
    "APS", supports={"3d", "2d"}, experimental=True, executable="kkrgen", mpi=False,
    input_files=("{DATASET_ADSI}.dos",),
    result_files=(
        *nr_spectroscopy_files("aps"),
        TaskFile("{DATASET_ADSI}.dos.brd",
                 condition=Greater("TASK.GAMMA", 0)),
    ),
)


def definition():
    return InputParametersDefinition(
        "aps",
        [
            CONTROL("APS"),
            MODE("SREL", allowed_op=("NONE", "BROOKS", "SIGMA"), warning_condition=warn_nr_mode),
            TAU(),
            ENERGY(emin=False, grid=1, ne=300, ne_min=2, single_contour=True),
            SITES(),
            STRCONST(),
            TASK("APS", add=[
                V("IT", Integer(min=1), 1, is_always_added=False),
                V("CL", CoreShell(max_n=5), "2P", is_always_added=False),
                V("CALCLS", False, info="Calculate (l,s)-resolved spectra."),
                V("OUTGNU", False, info="Write additional gnuplot data."),
                V("GAMMA", float, is_optional=True, warning_condition=WarnIf(GreaterEqual(0, "TASK.GAMMA"),
                                           "GAMMA<=0 disables DOS broadening."),
                  info="DOS broadening in eV; nonpositive values disable broadening."),
            ]),
        ],
        info="Appearance-potential spectroscopy from existing DATASET.dos (ASA).",
        description="Requires old-format spin-polarized DOS on a uniform increasing mesh starting at EF. "
                    "ENERGY.NE must be at least the number of energies in the DOS mesh. "
                    "FULLPOT, DMFT and LDA+U are unsupported."
    )
