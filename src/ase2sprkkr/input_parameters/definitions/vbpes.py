"""Angle-integrated valence photoemission in KKRGEN (SPR-KKR 9.7)."""
from ...common.configuration_definitions import case
from ...common.configuration_expressions import And, If, In, IsSet, NotSet, Not, Value, WarnIf
from ...common.grammar_types import Integer, Keyword
from ..input_parameters_definitions import InputParametersDefinition, InputValueDefinition as V
from ..task_definition import TaskDefinition
from ..task_file import TaskFile
from .shared.file_manifests import TAU_DIR
from .shared.filenames import dataset_adsi
from .shared.geometry import direction_vector
from .sections import CONTROL, ENERGY, MODE, SITES, STRCONST, TASK, TAU


def _final_state_photon_label(parameters):
    """Return the integer photon-energy label used in VBPES final-state files."""
    energy = parameters.TASK.EPHOT()
    # Photon-energy aliases 1 and 2 select Mg and Al K-alpha; filenames truncate the resulting energy.
    if 0.5 <= energy < 1.5:
        return 1253
    if 1.5 <= energy < 2.5:
        return 1486
    return int(energy)


_USES_FINAL_STATE_TAU = And(Value("TASK.USETAUNN"), Not(Value("TASK.USETFIN")))


def _final_state_tau(parameters):
    return f"{dataset_adsi(parameters)}.tau.dir.F_{_final_state_photon_label(parameters)}"


def _final_state_dos(parameters):
    return f"{dataset_adsi(parameters)}.dos.F_{_final_state_photon_label(parameters)}"


task = TaskDefinition(
    "VBPES", supports={"3d", "2d"}, experimental=True,
    executable="kkrgen", mpi=False,
    input_files=(TAU_DIR,),
    cache_files=(TaskFile(_final_state_tau, kind="directory", condition=_USES_FINAL_STATE_TAU),),
    output_files=(TaskFile("arpes.dat", scientific=True),
                  TaskFile("arpes_spol.dat", scientific=True),
                  "spin.matrix.xps", TaskFile(_final_state_dos, condition=_USES_FINAL_STATE_TAU)),
)


custom_geometry = In("TASK.GEOMETRY", (3, 4))
photon_angles = IsSet("TASK.TETPH")


def definition():
    energy = ENERGY(allow_single_point=True, emax=None, grid=3, ne=300, ime=0.01,
                    add=[V("ERANGE", float, is_optional=True, info="Occupied energy window below EF, in eV; overrides EMIN.")])
    return InputParametersDefinition(
        "vbpes",
        [
            CONTROL("VBPES"),
            MODE(allowed_modes=("FREL",)),
            TAU(directory=True),
            energy,
            SITES(),
            STRCONST(),
            TASK("VBPES", add=[
                V("EPHOT", float, 1253.6, is_always_added=False, info="Photon energy in eV; values rounding to 1 or 2 select Mg Kα (1253.6 eV) or Al Kα (1486.6 eV), respectively."),
                V("DEFEP0", float, 0.0, is_always_added=False, info="Energy offset in eV; reported but does not shift the VBPES spectrum."),
                V("ME", Keyword("ADA", "NAB"), "ADA", is_always_added=False),
                V("MODE", Integer(min=1, max=3), 2, is_always_added=False, info="Matrix-element mode; FULLPOT forces 2."),
                V("EWORK", float, is_optional=True, info="Work function in eV; reported but does not affect the spectrum."),
                V("GEOMETRY", Integer(min=0, max=4), 0, is_always_added=False,
                  info="Built-in geometries 0, 1, 2 set the electron direction along z, x, y, respectively; "
                       "3 or 4 selects custom photon geometry using angles or a vector."),
                V("QVEC", direction_vector(), is_optional=True,
                  warning_condition=WarnIf(And(Not(custom_geometry), IsSet("TASK.QVEC")),
                    "Built-in geometry overwrites one QVEC component without renormalizing.")),
                *case({
                    custom_geometry: [
                        V("TETPH", float, is_optional=True, info="Photon polar angle in degrees."),
                        V("PHIPH", float, is_optional=True,
                          is_required=If(photon_angles, "TETPH requires PHIPH.", False),
                          info="Photon azimuth in degrees."),
                        V("QVECPH", direction_vector(), is_optional=True,
                          is_required=If(NotSet("TASK.TETPH"), "Custom geometry requires TETPH/PHIPH or QVECPH.", False),
                          warning_condition=WarnIf(And(photon_angles, IsSet("TASK.QVECPH")),
                            "TETPH/PHIPH override QVECPH."),
                          info="Photon direction; used when TETPH is omitted."),
                    ],
                    True: [],
                }, strict=False),
                V("NSPIN", direction_vector(), is_optional=True, info="Spin direction; omitted means minus the resulting QHAT."),
                V("ImEFIN", float, is_optional=True, info="Final-state broadening in Ry; if omitted, the imaginary part of the last energy on the first contour is used."),
                V("USETAUNN", False, warning_condition=WarnIf(
                    And(Value("TASK.USETFIN"), Value("TASK.USETAUNN")),
                    "USETFIN disables USETAUNN in VBPES."),
                  info="Use or calculate the final-state TAU directory."),
                V("USETFIN", False, info="Single-site final state; disables USETAUNN."),
            ]),
        ],
        info="Angle-integrated valence-band photoemission (KKRGEN).",
        description="Requires the initial-state TAU directory. Full relativity is required. "
                    "The GRV matrix-element form is unsupported. "
                    "FULLPOT calculations have not been verified."
    )
