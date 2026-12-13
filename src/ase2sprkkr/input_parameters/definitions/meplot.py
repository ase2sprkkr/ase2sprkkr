"""Dipole matrix-element plots.

BAND scans initial electron energies at fixed photon energy, or photon energies
at one initial electron energy. CORE scans final electron energies. The source
fixes m_j=1/2 and polarization q=0; neither is an input parameter.
"""

from ...common.configuration_definitions import switch
from ...common.configuration_expressions import And, Equal, ErrorIf, Greater, If, Not, RequireGreater, Value, WarnIf
from ...common.grammar_types import Integer, Keyword
from ...sprkkr.sprkkr_grammar_types import CoreShell
from ...common.warnings import DataValidityError, only_complete
from ..input_parameters_definitions import InputParametersDefinition, InputValueDefinition as V
from ..task_definition import TaskDefinition
from ..task_file import TaskFile
from .shared.file_manifests import orbital_label
from .shared.filenames import dataset_adsi
from .sections import CONTROL, ENERGY, MODE, SITES, STRCONST, TASK, TAU
from .sections.energy import ENERGY_NE_GT_ONE


photon_scan = And(Equal("TASK.INITIALSTATE", "BAND"),
                  Greater("TASK.NEPHOT", 1))


def _matrix_element_files(parameters):
    dataset = dataset_adsi(parameters)
    task = parameters.TASK

    if task.INITIALSTATE() == "CORE":
        state_label = task.CL()
    else:
        angular_momentum = task.L()
        state_label = "VB" if angular_momentum is None else orbital_label(angular_momentum)

    sefin = 0 if photon_scan(parameters) else task.SEFIN()
    if sefin:
        state_label = f"{state_label}_SE{sefin}"
    yield f"{dataset}_{state_label}_*.agr"

    if sefin:
        yield f"{dataset}_SEfin_E_SE{sefin}_*.agr"
        yield f"{dataset}_SEfin_r_SE{sefin}_*.agr"


task = TaskDefinition(
    "MEPLOT",
    supports={"3d", "2d"},
    experimental=True,
    executable="kkrgen",
    mpi=False,
    result_files=(TaskFile(_matrix_element_files, kind="pattern"),),
)


@only_complete
def _validate_orbital(parameters):
    task = parameters.TASK
    nl = parameters.SITES.NL(allow_dangerous=False)
    if nl is None or not len(nl):
        return

    state = task.INITIALSTATE(allow_dangerous=False)
    if state == "CORE":
        shell = task.CL(allow_dangerous=False)
        l = "SPDF".index(shell[1]) if shell else None
    elif state == "BAND":
        l = task.L(allow_dangerous=False)
    else:
        return

    # SPR-KKR enforces a global NL >= 2, but may retain smaller local cutoffs.
    if l is not None and l >= max(2, max(nl)):
        return DataValidityError(
            "The selected initial orbital requires SITES.NL > l (global cutoff).",
            paths=(("SITES", "NL"), ("TASK", "CL" if state == "CORE" else "L")))


def definition():
    energy = ENERGY(allow_single_point=True, emax=None, grid=3, ne=If(photon_scan, 1, 300), ime=0.01)
    energy["EMAX"].set_info("Upper electron energy in Ry; omitted means the Fermi energy")
    energy["NE"].validators += (ErrorIf(
        And(photon_scan, ENERGY_NE_GT_ONE),
        "Photon scans require ENERGY.NE=1: ME_PLOT otherwise overwrites "
        "each photon curve at every initial electron energy.",
        paths=(("ENERGY", "NE"), ("TASK", "NEPHOT")),
    ),)
    return InputParametersDefinition(
        "meplot",
        [
            CONTROL("MEPLOT"),
            MODE(
                warning_condition=WarnIf(
                    Not(Equal("MODE.MODE", "FREL")),
                    "MEPLOT constructs relativistic kappa/j/m_j channels. "
                    "Other MODE.MODE settings are not verified; use fully relativistic mode.",
                ),
            ),
            TAU(),
            energy,
            SITES(),
            STRCONST(),
            TASK("MEPLOT", add=[
                V("ITSEL", Integer(min=1), 1, is_always_added=False,
                  info="Atomic type index."),
                V("IPRINT", int, Value("CONTROL.PRINT"), is_required=False, is_always_added=False,
                  info="Output verbosity for the matrix-element calculation; overrides CONTROL.PRINT."),
                V("INITIALSTATE", Keyword("BAND", "CORE"), "BAND", is_always_added=False,
                  info="BAND: ENERGY specifies initial states; CORE: ENERGY specifies final states."),
                *switch("INITIALSTATE", {
                    "CORE": [
                        V("CL", CoreShell(max_n=6), "2P", is_always_added=False,
                          info="Initial core shell."),
                    ],
                    "BAND": [
                        V("L", Integer(min=0), is_optional=True,
                          info="Select initial BAND orbital l. If omitted, all initial band orbitals are included."),
                        # SPR-KKR interprets even NEPHOT=1 as a photon-energy scan.
                        V("NEPHOT", Integer(min=1), 1, is_always_added=False,
                          write_condition=Not(Equal("TASK.NEPHOT", 1)),
                          info="Number of photon energies. For >1 supply both bounds and ENERGY.NE=1."),
                        *switch(Greater("TASK.NEPHOT", 1), {
                            False: [
                                V("EPHOT", float, 100.0, is_always_added=False,
                                  info="Fixed photon energy in eV."),
                            ],
                            True: [
                                V("EPHOTMIN", float, info="Minimum photon energy in eV."),
                                V("EPHOTMAX", float,
                                  validators=RequireGreater("TASK.EPHOTMAX", "TASK.EPHOTMIN"),
                                  info="Maximum photon energy in eV."),
                            ],
                        }),
                    ],
                }),
                V("NONMAG", False,
                  info="Suppress the selected type's magnetic field and apply nonmagnetic dipole selection rules. "
                       "This TASK flag is distinct from CONTROL.NONMAG."),
                V("SEFIN", Integer(min=0, max=3), 0, is_always_added=False,
                  write_condition=Not(photon_scan),
                  warning_condition=WarnIf(And(photon_scan, Value("TASK.SEFIN")),
                    "SPR-KKR disables TASK.SEFIN when NEPHOT>1."),
                  info="Final-state self energy: 0 none; 1 Hedin-Lundqvist; 2 Dirac-Hara; "
                       "3 Dirac-Hara real and Hedin-Lundqvist imaginary part. Disabled in photon scans."),
            ]),
        ],
        validators=_validate_orbital,
        info="Plot dipole matrix elements for core/band initial states (serial).",
        description="ME_PLOT fixes initial m_j=1/2 and polarization q=0. "
                    "Full-potential calculations have not been verified. "
                    "Photon scans must use a single initial electron energy."
    )
