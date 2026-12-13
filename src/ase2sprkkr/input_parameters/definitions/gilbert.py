"""Gilbert task input parameters definition"""

from ...common.configuration_definitions import switch
from ...common.configuration_expressions import And, Equal, Greater, IsSet, Value, WarnIf
from ...common.grammar_types import Real, Keyword, Integer
from ...common.warnings import DataValidityError, DataValidityWarning, only_complete
from ..input_parameters_definitions import InputParametersDefinition, InputValueDefinition as V
from ..task_definition import TaskDefinition
from ..task_file import TaskFile
from .shared.file_manifests import TAU_DIR
from .sections import CONTROL, TAU, ENERGY, SITES, TASK, MODE, CPA, STRCONST
from .shared.filenames import map_filename


task = TaskDefinition(
    "GILBERT",
    supports={"3d", "2d"},
    executable="kkrchi",
    cache_files=(TAU_DIR,),
    input_files=(TaskFile("{TASK.FLUCTFIL}", condition=And(
        Equal("TASK.SETFLUCT", "M_T"), Value("TASK.FLUCTFIL"))),),
    result_files=(
        "{DATASET_ADSI}alfa_x.dat",
        "{DATASET_ADSI}alfa_T.dat",
        "{DATASET_ADSI}_alfa_T.agr",
    ),
)


@only_complete
def _validate_gilbert(parameters):
    task = parameters.TASK
    mode = task.SETFLUCT(allow_dangerous=False)
    if mode == "M_T" or task.SETFLUCT.is_dangerous():
        return

    low, high, count = (task[name](allow_dangerous=False)
                        for name in ("TMPMIN", "TMPMAX", "NTMP"))
    temperature_scan = high is not None and count is not None and count > 1
    if mode is None:
        present = [task[name].is_set() for name in ("TMPMIN", "TMPMAX", "NTMP")]
        if any(present) and not all(present):
            yield DataValidityError("Lattice-only temperatures require TMPMIN, TMPMAX and NTMP together.",
                                    paths=[f"TASK.{name}" for name in ("TMPMIN", "TMPMAX", "NTMP")])
            return
        yield from _validate_lattice_temperatures(task, low, high, count, temperature_scan)
    elif mode == "MLIN":
        yield from _validate_mlin(task, low, high, count, temperature_scan)

    if temperature_scan and low is not None and high < low:
        yield DataValidityWarning("TMPMAX is below TMPMIN; the temperature mesh is descending.",
                                  paths=("TASK.TMPMIN", "TASK.TMPMAX"))


def _validate_lattice_temperatures(task, low, high, count, temperature_scan):
    no_vibrations = (task.NVIBRA(allow_dangerous=False) in (None, 1)
                     and task.INITSVEC(allow_dangerous=False) in (None, 0)
                     and not (task.NVIBRA.is_dangerous() or task.INITSVEC.is_dangerous()))
    if no_vibrations and low is not None and low > 1e-6:
        # A positive starting temperature requires lattice displacements.
        yield DataValidityError("Lattice-only temperatures require NVIBRA>1 or INITSVEC=1 when TMPMIN>1e-6 K.")
        return
    if not temperature_scan or low is None or low == high:
        return
    if no_vibrations:
        yield DataValidityWarning("SPR-KKR does not advance temperatures without lattice vibrations "
                                  "or SETFLUCT. Set NVIBRA>1 or INITSVEC=1 for thermal displacements; "
                                  "use SETFLUCT=MLIN with NFPHI=1 for a regular temperature mesh.")
        return
    # The lattice-only temperature mesh advances only below 1 K.
    penultimate_temperature = high - (high - low) / (count - 1)
    if max(low, penultimate_temperature) >= 1:
        yield DataValidityWarning("SPR-KKR may repeat temperatures in a lattice-only mesh. "
                                  "Use SETFLUCT=MLIN with NFPHI=1 instead.")


def _validate_mlin(task, low, high, count, temperature_scan):
    ntheta = task.NFTET(allow_dangerous=False)
    nphi = task.NFPHI(allow_dangerous=False)
    # MLIN collapses NFLUCT to one when NFPHI=1, but the mesh generator
    # still iterates over NFTET>2 for ordinary (theta-independent) potentials.
    if ntheta is not None and ntheta > 2 and nphi == 1:
        yield DataValidityError("MLIN with NFTET>2 requires NFPHI>1 to avoid an out-of-bounds native mesh.",
                                paths=("TASK.NFTET", "TASK.NFPHI"))
    elif ntheta is not None and ntheta > 1 and nphi is not None and nphi > 1:
        yield DataValidityWarning("MLIN with NFTET>1 uses Weiss-field weights, but MLIN does not initialize "
                                  "the Weiss fields for that model. Use NFTET=1 for conical M(T).")
    if ntheta == 1 and nphi is not None and nphi > 1:
        slope = task.DMAGDT(allow_dangerous=False)
        if slope is not None and not any(task[name].is_dangerous()
                                         for name in ("TMPMIN", "TMPMAX", "NTMP")):
            max_temperature = low if low is not None else 0.
            if temperature_scan:
                max_temperature = max(max_temperature, high)
            # Reduced magnetization must lie in [-1, 1] for conical and two-state DLM.
            if slope * max_temperature > 2:
                yield DataValidityError("MLIN requires DMAGDT*T <= 2 at every temperature "
                                        "for valid normalized magnetization.",
                                        paths=("TASK.DMAGDT", "TASK.TMPMIN", "TASK.TMPMAX"))
    if count is not None and high is None and not task.TMPMAX.is_dangerous():
        yield DataValidityWarning("MLIN ignores NTMP without TMPMAX.")
    elif high is not None and count in (None, 1) and not task.NTMP.is_dangerous():
        yield DataValidityWarning("MLIN ignores TMPMAX when NTMP is omitted or one.")


def definition():
    energy = ENERGY(single_contour=True, emin=False)
    energy["GRID"].fixed_value = 0
    energy["NE"].fixed_value = 1
    return InputParametersDefinition(
        "gilbert",
        [
            CONTROL("GILBERT", fixed_nonmag=False),
            MODE(allowed_modes=("FREL",)),
            TAU(directory=True, allowed_bzint=("POINTS",)),
            energy,
            SITES(nl=4),
            STRCONST(),
            CPA(),
            TASK("GILBERT", add=[
                V(
                    "SETFLUCT",
                    Keyword(
                        {
                            "MLIN": "Linear temperature mesh with optional linear M(T)=1-DMAGDT*T spin fluctuations; lattice vibrations can be combined.",
                            "M_T": "Temperature mesh and magnetization read from FLUCTFIL; spin fluctuations and lattice vibrations can be combined.",
                        }
                    ),
                    default_value=None,
                    is_required=False,
                    info="Finite temperature calculation mode",
                ),
                *switch("SETFLUCT", {
                    "MLIN": [
                        V("TMPMIN", Real(min=0), is_required=False,
                          info="Initial temperature in K. MLIN defaults to 0 K; without SETFLUCT "
                               "all three mesh parameters are required together."),
                        V("TMPMAX", Real(min=0), is_required=False,
                          info="Final temperature in K. MLIN uses a single point if omitted."),
                        V("NTMP", Integer(min=1), is_required=False,
                          info="Number of temperature points; MLIN defaults to one."),
                        V("NFTET", Integer(min=1), 1, is_always_added=False,
                          info="Number of polar spin-grid angles (theta)."),
                        V("NFPHI", Integer(min=1), 1, is_always_added=False,
                          info="Number of azimuthal spin-grid angles (phi)."),
                        V("DMAGDT", Real(min=0), is_optional=True,
                          is_required=Greater("TASK.NFPHI", 1),
                          warning_condition=WarnIf(And(Equal("TASK.NFPHI", 1), IsSet("TASK.DMAGDT")),
                                                   "MLIN ignores DMAGDT when NFPHI=1."),
                          info="Slope of normalized M(T); required when NFPHI>1."),
                    ],
                    "M_T": [
                        V("FLUCTFIL", str, value_mapping=map_filename,
                          info="File containing temperature-dependent magnetization from experiment or simulation."),
                        "NFTET",
                        "NFPHI",
                    ],
                    None: ["TMPMIN", "TMPMAX", "NTMP"],
                }),
                V(
                    "NVIBRA",
                    Integer(min=1),
                    is_required=False,
                    info="Number of directions for atomic displacements representing thermal lattice vibrations",
                ),
                V("TDEBYE", Real(min=0), is_optional=True, info="Debye temperature in K for lattice displacements."),
                V("INITSVEC", Integer(min=0, max=1), is_optional=True, info="0 uses predefined atomic displacement directions; 1 generates directions."),
            ]),
        ],
        validators=_validate_gilbert,
        description="Gilbert damping at the Fermi energy for periodic, fully relativistic magnetic systems. Requires KMROT=0. "
                    "Compatible initialization TAU data may be required. "
                    "MCS, RDLM and NLCPA workflows have not been verified.",
        info="The Gilbert damping parameter calculation"
    )
