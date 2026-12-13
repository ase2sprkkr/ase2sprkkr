"""Stoner parameter and magnetic susceptibility."""
from ...common.configuration_expressions import And, Equal, IsSet, Not, Value, WarnIf
from ..input_parameters_definitions import InputParametersDefinition, InputValueDefinition as V
from ..task_definition import TaskDefinition
from ..task_file import TaskFile
from .shared.file_manifests import TAU_DIR
from .sections import CONTROL, ENERGY, MODE, SITES, STRCONST, TASK, TAU


task = TaskDefinition(
    "STONER", experimental=True, executable="kkrgen", mpi=False,
    supports={"3d", "2d"}, cache_files=(TAU_DIR,), result_files=(
        TaskFile("{DATASET_ADSI}_*_g-spin.dat", kind="pattern"),
        TaskFile("{DATASET_ADSI}_*_g-orb.dat", kind="pattern"),
        TaskFile("{DATASET_ADSI}_*_VWN_A-xc.dat", kind="pattern"),
    ))


def definition():
    energy = ENERGY(
        emin=None, emax=False, single_contour=True,
        add=[
            V("EMAX", float, fixed_value=Value("ENERGY.EMIN"), is_optional=True,
              info="Same energy as EMIN"),
            V("EMAXEV", float, fixed_value=Value("ENERGY.EMINEV"), is_optional=True,
              info="Same energy as EMINEV"),
        ],
    )
    energy["GRID"].fixed_value = 0
    energy["NE"].fixed_value = 1
    energy["ImE"].fixed_value = 0.0
    energy["EMIN"].set_info("Absolute evaluation energy in Ry; omit to use the Fermi energy")
    energy["EMINEV"].set_info("Evaluation energy relative to the Fermi level in eV")
    warning = ("The standard Stoner parameter is evaluated at the Fermi energy; "
               "results at other energies are nonstandard.")
    energy["EMIN"].warning_condition = WarnIf(IsSet("ENERGY.EMIN"), warning)
    energy["EMINEV"].warning_condition = WarnIf(
        And(IsSet("ENERGY.EMINEV"), Not(Equal("ENERGY.EMINEV", 0))), warning)
    sites = SITES()
    sites["NL"].type.type.min = 3
    return InputParametersDefinition(
        "stoner",
        [
            CONTROL("STONER"),
            MODE(allowed_modes=("FREL",)),
            TAU(directory=True),
            energy,
            sites,
            STRCONST(),
            TASK("STONER"),
        ],
        info="Stoner parameter from the DOS and radial wave functions (at EF by default).",
        description="Uses the VWN susceptibility kernel. "
                    "Reuses stored scattering-path operators when available; otherwise calculates them. "
                    "Only serial calculations are supported. "
                    "Embedded clusters are unsupported: the host DOS and wave functions used by the susceptibility calculation "
                    "may be incorrect or unavailable. "
                    "Only the fully relativistic, single-energy workflow is exposed. "
                    "FULLPOT calculations have not been verified."
    )
