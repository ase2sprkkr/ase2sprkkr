"""CONTROL section definition."""
from ....common.grammar_types import Integer, flag
from ...input_parameters_definitions import InputValueDefinition as V, InputSectionDefinition as Section
from ..shared.filenames import map_filename
from ..shared.identifiers import _DatasetString, _AdsiString, _FilenameString


def CONTROL(ADSI, add=(), *, fixed_nonmag=None):
    """Create the definition of the CONTROL section of the task input file.

    Parameters
    ----------
    ADSI: string
      the default value for the ADSI parameter of the resulting section
    add: iterable
      additional CONTROL options
    fixed_nonmag: bool or None
      fixed NONMAG flag, or None to leave it editable

    Return
    ------
    CONTROL: InputSectionDefinition
    """

    return Section(
        "CONTROL",
        [
            V(
                "DATASET",
                _DatasetString(),
                "case",
                is_required=True,
                result_is_visible=True,
                value_mapping=map_filename,
                info="Filename prefix, optionally including directories. Input delimiters, whitespace and shell "
                     "expansions are forbidden; the path cannot start with - or ~. "
                     "If ADSI is nonempty, it is appended to the prefix with an underscore.",
            ),
            V(
                "SFNFIL",
                _FilenameString(),
                default_value=_sfnfil_default,
                is_always_added=False,
                value_mapping = map_filename,
                info="Shape-function file used for full-potential calculations.",
            ),
            V("ADSI", _AdsiString(), ADSI, is_required=False,
              write_condition=_adsi_write_condition,
              info="Filename suffix appended to DATASET with an underscore; empty means no suffix. "
                   "Directories and literal punctuation are allowed; input delimiters, whitespace and shell "
                   "expansions are forbidden."),
            V(
                "POTFIL",
                _FilenameString(),
                is_required="save",
                value_mapping = map_filename,
                info="The potential file (see SPRKKR documentation for its format). It isn't necessary to set it, it will be set by the calculator.",
            ),
            V(
                "POTFIL_CLU",
                _FilenameString(),
                is_required=False,
                is_optional=True,
                value_mapping=map_filename,
                info="Embedded cluster potential file, used together with the host POTFIL.",
            ),
            V(
                "CLUTYPE",
                str,
                is_required=False,
                is_optional=True,
                info="Cluster calculation mode; 'embedded' selects an embedded cluster.",
            ),
            V(
                "KRWS",
                Integer(min=0, max=1),
                1,
                info="If it is 0, RWS is taken from the potential file and scaled. If 1, RWS is calculated by scaling the muffin-tin radii by a common scaling factor. (This setting is forced in the case of FULLPOT.)",
            ),
            V(
                "KRMT",
                {
                    "0": "RMT is taken from the potential file",
                    "1": "RMT = min( x*RWS )",
                    "2": "RMT = min( d_ij / 2 )",
                    "3": "RMT from atomic charge density (=> KRWS=1)",
                    "4": "RMT from atomic Hartree potential (=> KRWS=1)",
                    "5": "RMT from total atomic potential (=> KRWS=1)",
                    "6": "take average of 3 and 4 (=> KRWS=1)",
                },
                default_value=None,
                info="It controls how the muffin-tin radii are calculated.",
                is_required=False,
            ),
            V(
                "PRINT",
                Integer(min=0, max=5),
                default_value=0,
                info="Output verbosity (0–5).",
            ),
            V(
                "NONMAG", flag, False, fixed_value=fixed_nonmag,
                is_always_added=fixed_nonmag is True,
                info="Treat the system as nonmagnetic, allowing higher symmetry and faster calculations.",
            ),
            V(
                "NOSYM",
                False,
                info="Disable symmetry, generally increasing computational cost.",
            ),
            V(
                "NOHFF",
                False,
                info="Disable hyper-fine-field calculation. It's disabled by default for SCF task. TASK.HFF takes precedence.",
            ),
            V(
                "FSOHFF",
                False,
                info="Calculate the relativistic decomposition of the hyperfine field into Fermi-contact, spin-dipolar, and orbital contributions. Sets SPLITSS automatically."
            ),
            *add,
        ],
    )


def _sfnfil_default(option):
    return option._parent.DATASET() + ".sfn"


def _adsi_write_condition(option):
    return bool(option())
