"""Field-induced XAS dichroism with externally supplied susceptibilities."""
from ...common.grammar_types import Integer, Real, SetOf, real
from ...sprkkr.sprkkr_grammar_types import CoreShell
from ...common.warnings import DataValidityError, DataValidityWarning, only_complete
from ..input_parameters_definitions import InputParametersDefinition, InputValueDefinition as V
from ..task_definition import TaskDefinition
from ..task_file import TaskFile
from .sections import CONTROL, TAU, MODE, CPA, STRCONST, ENERGY, TASK, SITES, SCF_FULLPOT


_SPECTRUM = "{DATASET_ADSI}_*_{TASK.CL:xray_shell}"
_SPECTRA = (
    _SPECTRUM + ".rat",
    *("{DATASET_ADSI}_*_" + kind + ".pol" for kind in ("ss", "ls", "sl", "ll")),
    *(_SPECTRUM + "_spec_" + kind for kind in ("0", "s", "o", "sr")),
    *(_SPECTRUM + "_" + kind + ".rat" for kind in ("SSZ", "SSX", "SST", "LLZ", "LLX", "LLT", "TOT")),
)


def _prints_green_function(parameters):
    print_level = parameters.TASK.PRINT()
    if print_level is None:
        print_level = parameters.CONTROL.PRINT()
    return print_level >= 1


task = TaskDefinition(
    "CHIXAS",
    supports={"3d", "2d"},
    experimental=True,
    executable="kkrchi",
    mpi=False,
    output_files=(*(TaskFile(pattern, kind="pattern", scientific=True) for pattern in _SPECTRA),
                  TaskFile("{DATASET_ADSI}_*_GG.dat", kind="pattern", condition=_prints_green_function)),
)


@only_complete
def _validate_chixas(parameters):
    TASK = parameters.TASK
    dos = TASK.NEF(all_values=True, allow_dangerous=False)
    if dos is None or not len(dos):
        return
    count = len(dos)
    for name in ("CHISPN", "CHIVV"):
        values = TASK[name](allow_dangerous=False)
        if values is not None and len(values) != count:
            yield DataValidityError(f"{name} must cover the same contiguous type count as NEF1..NEFn.",
                                    path=("TASK", name))
    it = TASK.ITXRAY(allow_dangerous=False)
    if it is not None and it > count:
        yield DataValidityError("ITXRAY exceeds the supplied type count.")
    if not TASK.CHISPN.is_set() and not TASK.CHIVV.is_set():
        yield DataValidityWarning("CHISPN and CHIVV are omitted; SPR-KKR uses zero spin and orbital susceptibilities.")


def definition():
    energy = ENERGY(grid=3, allowed_grids=(3,), single_contour=True, emax=4.0, ne=180, ime=0.01)
    energy["EMAX"].set_info("Upper spectral energy in Ry; explicit ASE choice.")
    energy["ImE"].type.gt = 0
    return InputParametersDefinition(
        "chixas",
        [
            CONTROL("CHIXAS"),
            MODE(allowed_modes=("FREL",)),
            TAU(allowed_bzint=("POINTS",)),
            energy,
            SITES(),
            STRCONST(),
            CPA(),
            SCF_FULLPOT(fixed=False),
            TASK("CHIXAS", add=[
                V("ITXRAY", Integer(min=1), 1, info="Atomic type of the absorbing atom."),
                V("CL", CoreShell(max_n=5), "2P", info="Initial core shell."),
                V("NEF", SetOf(Real(min=0), min_length=1), is_repeated="NUMBERED", is_optional=True, is_required=True,
                  info="Angular-momentum-resolved DOS at the Fermi energy for each atomic type (NEF1, NEF2, ...), in SPR-KKR normalization."),
                V("CHISPN", SetOf(real, min_length=1), is_optional=True,
                  info="Per-type spin susceptibility in 10^-6 cm^3/mol; zero if omitted."),
                V("CHIVV", SetOf(real, min_length=1), is_optional=True,
                  info="Per-type total orbital susceptibility in 10^-6 cm^3/mol; split equally between spins, zero if omitted."),
                V("ABSUNIT", False, info="Use absolute absorption units."),
                V("PRINT", Integer(min=0), is_optional=True, info="Output verbosity."),
            ]),
        ],
        validators=_validate_chixas,
        info="Field-induced magnetic circular dichroism in XAS",
        description="Serial periodic ASA FREL CHIXAS with supplied NEF for every potential type. "
                    "CHISPN and CHIVV may be supplied independently; omitted susceptibilities default to zero in the native calculation. "
                    "Ensure the supplied DOS and susceptibilities correspond to the potential. "
                    "Spin-resolved orbital input, restart and TAU reuse have not been verified."
    )
