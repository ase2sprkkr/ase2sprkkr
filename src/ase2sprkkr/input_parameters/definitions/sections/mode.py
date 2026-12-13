"""MODE section definition."""
from ....common.grammar_types import DefKeyword, Keyword, SetOf
from ...input_parameters_definitions import InputValueDefinition as V, InputSectionDefinition as Section


def MODE(default="FREL", *, warning_condition=None,
         allowed_modes=("FREL", "NREL", "SREL", "SP-SREL"), allowed_op=None,
         add=(), is_expert=True, is_optional=True):
    """Create MODE with an optional default, warning and extra options.

    allowed_modes restricts the available relativistic modes. The effective
    mode follows the task-specific default unless explicitly set. allowed_op restricts
    the beyond-DFT methods; its first entry is the default (normally NONE).
    """
    choices = {
        "NREL": "work in the nonrelativistic mode",
        "SREL": "work in the scalar-relativistic mode",
        "SP-SREL": "work in the spin-polarized scalar-relativistic mode",
        "FREL": "work in the fully relativistic mode",
    }
    op_choices = {
        "NONE": "Use just DFT approach.",
        "DMFT": "Dynamical mean-field theory",
        "LDA+U": "Hubbard correction",
        "BROOKS": "Brooks orbital polarization correction",
        "SIGMA": "Self-energy–based many-body approach",
    }
    if allowed_op is not None:
        op_choices = {name: op_choices[name] for name in allowed_op}
    return Section(
        "MODE",
        [
            V(
                "MODE",
                Keyword({name: choices[name] for name in allowed_modes}),
                default,
                is_required=False,
                is_always_added=False,
                warning_condition=warning_condition,
                name_in_grammar=False,
                info="Relativistic and spin-polarization mode. If omitted, the task-specific default applies (normally fully relativistic).",
            ),
            V(
                "MDIR",
                SetOf(float, length=3),
                is_required=False,
                info="Common magnetisation direction vector with x, y and z in Cartesian coordinates. The normalisation is arbitrary.",
                is_repeated="DEFAULTDICT",
                is_always_added=False,
            ),
            V(
                "MALF",
                float,
                is_required=False,
                info="First angle specifying the magnetic-moment direction.",
                description="If omitted, the corresponding angle is derived from MDIR.",
            ),
            V(
                "MBET",
                float,
                is_required=False,
                info="Second angle specifying the magnetic-moment direction.",
                description="If omitted, the corresponding angle is derived from MDIR.",
            ),
            V(
                "MGAM",
                float,
                is_required=False,
                info="Third angle specifying the magnetic-moment direction.",
            ),
            V(
                "C",
                1.0,
                info="Scale the speed of light for a given atom type.",
                is_repeated="DEFAULTDICT",
                is_required=False,
                is_always_added=False,
            ),
            V(
                "SOC",
                1.0,
                info="Scale the strength of the spin-orbit coupling for atom type.",
                is_repeated="DEFAULTDICT",
                is_required=False,
                is_always_added=False,
            ),
            V(
                "LLOYD",
                False,
                info="Use Lloyd formula for scattering operator. It can improve the accuracy of the Fermi energy.",
            ),
            V(
                "OP",
                DefKeyword(op_choices),
                info = "Beyond-DFT methods",
                is_required = False,
                is_always_added = False
            ),
            V(
                "LOPT",
                SetOf(Keyword("d", "f", "n")),
                info = "Correlated orbital manifold (d or f shell) where the Hubbard U correction is applied",
                is_required = False,
                is_always_added = False
            ),
            V(
                "IEREF",
                DefKeyword({
                  0: "EREF = EBAND_LOP/NOS_LOP, e.g. centre of mass for LOP band (Don't work well for f-states)",
                  1: "EREF = resonance energy of the phase shift.",
                  2: "EREF = energy where the single-site DOS shows a maximum for the desired d or f states",
                  -1: "EREF taken from input",
                }),
                info = "How is the reference energy EREF defined for the Hubbard correction?",
                is_required = False,
                is_always_added = False
            ),
            V(
                "EREF",
                0.7,
                info="The default value for the Hubbard correction reference energy, used if IEREF = -1",
                is_required = False,
                is_always_added = False
            ),
            V(
                "UMODE",
                DefKeyword({
                  "ROTI": 'Fully rotational invariant(Liechtenstein et al.)',
                  "DUDA": 'Spherically averaged (Dudarev et al.) (U_eff = U - J)',
                }),
                info="Choice of DFT+U formulation",
                is_required = False,
                is_always_added = False
            ),
            V( "UEFF",
                SetOf(float),
                info="Array of U parameter (on-site Coulomb repulsions) for each atomic type",
                is_required = False,
                is_always_added = False
            ),
            V( "JEFF",
                SetOf(float),
                info="Array of J parameter (Hund’s exchange interaction) for each atomic type",
                is_required = False,
                is_always_added = False
            ),
            *add,
        ],
        is_expert=is_expert,
        is_optional=is_optional,
        info="Relativity and spin settings. Most tasks default to full relativity; some, "
        "such as APS and NRAES, use scalar relativity instead. SP-SREL selects a "
        "spin-polarized scalar-relativistic calculation where supported.",
    )
