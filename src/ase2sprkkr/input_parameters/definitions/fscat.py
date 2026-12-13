"""FSCAT input for the fixed backscattering geometries in SPR-KKR 9.7."""
from ...common.configuration_expressions import Equal, Not, WarnIf
from ..input_parameters_definitions import InputParametersDefinition
from ..task_definition import TaskDefinition
from ..task_file import TaskFile
from .sections import CONTROL, ENERGY, MODE, SITES, STRCONST, TASK, TAU


task = TaskDefinition(
    "FSCAT",
    supports=(),
    experimental=True,
    executable="kkrgen",
    mpi=False,
    output_files=(TaskFile("{DATASET_ADSI}_GEO?_*.agr", kind="pattern"),),
)


def _nl_valid(values):
    return bool(max(values, default=0) >= 2) or "FSCAT needs NL>=2: CALC_CHPLM accesses l=1."


def _nonuniform_nl(option):
    nl = option(allow_dangerous=False)
    return nl is not None and len(set(nl)) > 1


def definition():
    energy = ENERGY(single_contour=True, allow_single_point=True, emax=None, grid=1, ne=300)
    energy["SPLITSS"].fixed_value = False
    energy["ImE"].fixed_value = 0.0
    sites = SITES()
    sites["NL"].type.condition = _nl_valid
    sites["NL"].warning_condition = WarnIf(
        _nonuniform_nl, "FSCAT overwrites local cutoffs with the global maximum NL.")
    return InputParametersDefinition(
        "fscat",
        [
            CONTROL("FSCAT"),
            MODE(allowed_op=("NONE", "BROOKS", "SIGMA"), warning_condition=WarnIf(
                Not(Equal("MODE.MODE", "FREL")), "FSCAT constructs relativistic kappa/spin channels; other MODE settings are unverified.")),
            TAU(),
            energy,
            sites,
            STRCONST(),
            TASK("FSCAT"),
        ],
        info="Scattering amplitude matrices for three fixed backscattering geometries (ASA, serial).",
        description="All atomic types are evaluated. Initial directions are [001], [100], "
                    "and [111]; final directions are their opposites. "
                    "The output energy axis is relative to EF in eV. FULLPOT, DMFT and LDA+U "
                    "are unsupported. Known spherical-harmonic indexing and zero-amplitude phase defects in SPR-KKR 9.7 "
                    "may affect numerical results."
    )
