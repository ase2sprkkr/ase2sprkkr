"""Radial core and band wave functions.

WFPLOT plots radial core or band wave functions and runs only in serial mode.
Full-potential calculations are unsupported. BAND uses only the first
energy point, not a spectrum over the supplied energy mesh.
"""

from ...common.configuration_definitions import switch
from ...common.configuration_expressions import Value, And, Equal, Not, Or, WarnIf
from ...common.grammar_types import Integer, Keyword
from ...sprkkr.sprkkr_grammar_types import CoreShell, MagneticQuantumNumber
from ...common.warnings import DataValidityError, only_complete
from ..input_parameters_definitions import InputParametersDefinition, InputValueDefinition as V
from ..task_definition import TaskDefinition
from ..task_file import TaskFile
from .shared.file_manifests import orbital_label
from .shared.filenames import dataset_adsi
from .sections import CONTROL, ENERGY, MODE, SCF_FULLPOT, SITES, STRCONST, TASK, TAU
from .sections.energy import AUXILIARY_MESH, ENERGY_NE_GT_ONE, conditional_energy_parameters


def _wavefunction_files(parameters):
    dataset = dataset_adsi(parameters)
    task = parameters.TASK

    if task.STATE() == "CORE":
        yield f"{dataset}_{task.CL()}_*.agr"
        return

    angular_momentum = task.L()
    label = "?" if angular_momentum is None else orbital_label(angular_momentum)
    yield f"{dataset}_{label}_*.agr"
    yield f"{dataset}_WF_match_l{label}_*.agr"


task = TaskDefinition(
    "WFPLOT",
    supports={"3d", "2d"},
    experimental=True,
    executable="kkrgen",
    mpi=False,
    result_files=(TaskFile(_wavefunction_files, kind="pattern"),),
)


def _uniform_nl(parameters):
    nl = parameters.SITES.NL(allow_dangerous=False)
    return int(nl[0]) if nl is not None and len(set(nl)) == 1 else None


@only_complete
def _validate_l(option):
    l = option(allow_dangerous=False)
    nl = _uniform_nl(option._root)
    if l is not None and nl is not None and l >= nl:
        return DataValidityError("TASK.L must be smaller than SITES.NL.")


def _mj_is_reduced(option):
    task = option._parent
    if task.STATE(allow_dangerous=False) == "CORE":
        shell = task.CL(allow_dangerous=False)
        l = "SPDF".index(shell[1]) if shell else None
    else:
        l = task.L(allow_dangerous=False)
        if l is None:
            nl = _uniform_nl(option._root)
            l = nl - 1 if nl is not None else None
    mj = option(allow_dangerous=False)
    return l is not None and mj is not None and abs(int(mj.split("/")[0])) > 2*l + 1


def definition():
    energy = ENERGY(
        allow_single_point=True, grid=3, ne=1, ime=0.01,
        emax=Value("ENERGY.EMIN", allow_dangerous=True),
        emaxev=Value("ENERGY.EMINEV", allow_dangerous=True),
    )
    energy["EMAX"].set_info("The same value as EMIN")
    energy["EMAXEV"].set_info("The same value as EMINEV")
    energy["EMAX"].is_hidden = energy["EMAXEV"].is_hidden = True
    conditional_energy_parameters(energy, Or(Equal("TASK.STATE", "BAND"), AUXILIARY_MESH))
    energy["NE"].warning_condition = WarnIf(And(Equal("TASK.STATE", "BAND"), ENERGY_NE_GT_ONE),
        "WFPLOT uses only the first energy point.")
    return InputParametersDefinition(
        "wfplot",
        [
            CONTROL("WFPLOT"),
            MODE(allowed_op=("NONE", "BROOKS", "SIGMA"), warning_condition=WarnIf(
                Not(Equal("MODE.MODE", "FREL")), "WFPLOT forces fully relativistic IREL=3; MODE.MODE is ignored.")),
            TAU(),
            energy,
            SITES(),
            STRCONST(),
            SCF_FULLPOT(fixed=False),
            TASK("WFPLOT", add=[
                V("ITSEL", Integer(min=1), 1, is_required=True,
                  info="One-based atomic-type index, not a lattice-site index. Required by WFPLOT."),
                V("STATE", Keyword("BAND", "CORE"), "BAND", is_always_added=False,
                  info="Plot band or core radial wave functions."),
                V("PRINT", int, Value("CONTROL.PRINT"), is_required=False, is_always_added=False,
                  info="Override CONTROL.PRINT inside WFPLOT."),
                *switch("STATE", {
                    "BAND": [
                        V("L", Integer(min=0), is_optional=True, validators=_validate_l,
                          info="Band orbital angular momentum. If omitted, use the highest l included for the first site of the selected atomic type."),
                    ],
                    "CORE": [
                        V("CL", CoreShell(max_n=6), "2P", is_always_added=False,
                          info="Core shell, such as 1S or 2P."),
                    ],
                }),
                V("MJ", MagneticQuantumNumber(),
                  "1/2", is_always_added=False,
                  warning_condition=WarnIf(_mj_is_reduced, "SPR-KKR reduces TASK.MJ to sign(MJ)*(l+1/2)."),
                  info="Half-integer m_j, written as e.g. +3/2 or -1/2; decimals are not accepted."),
            ]),
        ],
        info="Plot radial core or band wave functions (ASA, fully relativistic, serial).",
        description="BAND plots only the first ENERGY point. CORE uses CL and MJ. "
                    "FULLPOT, DMFT and LDA+U are unsupported by SPR-KKR 9.7."
    )
