"""Small shared section definitions."""
from ....common.grammar_types import DefKeyword, Integer, SetOf, flag
from ...input_parameters_definitions import InputValueDefinition as V, InputSectionDefinition as Section


def STRCONST():
    return Section(
        "STRCONST",
        [
            V("ETA", float, is_optional=True, info="Ewald parameter"),
            V("RMAX", float, is_optional=True, info="Convergence radius in real space"),
            V("GMAX", float, is_optional=True, info="Convergence radius in reciprocal space"),
        ],
        is_expert=True,
        is_optional=True,
        info="The calculation of the ~k-dependent KKR structure constant matrix G(~k, E) is controlled by "
        "three convergence parameters. ETA determines the relative weight of the real and reciprocal "
        "space lattice sums, that are determined by the convergence radii RMAX and GMAX, respectively. "
        "These convergence parameters have to be optimised anew if the lattice structure, the "
        "lattice parameter or the energy or ~k-range used is changed. This is done by the program if "
        "no values are applied via the input file. In some cases, in particular if one works at high "
        "energies, it might be necessery to set the convergence by hand. For this purpose one can start "
        "from the values set by kkrgen or kkrscf (see the output file).",
    )


def SITES(nl=None):
    return Section(
        "SITES",
        [
            V(
                "NL",
                SetOf(Integer(min=1), min_length=1), nl,
                is_optional=True,
                info="Angular momentum cutoff (NL = l_max + 1)",
                description="The KKR-method is a minimum basis set method. This means that the angular-momentum "
                "expansion can be chosen according to the atomic properties of the atomic types. For transition "
                "metals it is therefore normally sufficient to have a maximum l-value of 2 (NL = 3). "
                "For systems with many atoms per unit cell it is in principle possible to set the l-expansion "
                "according to the atomic types on the lattice sites. SPR-KKR uses a global cutoff of at least "
                "2 and the maximum local cutoff. Fully relativistic calculations may retain smaller local "
                "cutoffs, including NL = 1 (s only); other relativity modes use the global cutoff for all sites. "
                "Not all tasks support different local cutoffs. Default is 3 for common and 4 for heavy elements.",
            )
        ],
        is_optional=True
    )


def CPA():
    return Section(
        "CPA",
        [
            V("NITER", 20, info="Maximum number of CPA iterations"),
            V("TOL", 0.0001, info="Convergence threshold for the CPA iterations"),
        ],
        is_expert=True,
        is_optional=True,
        info="""For a system with substitutional disorder, the CPA is used. The listed variables control the CPA cycle """,
    )


def SPEC():
    return Section(
        "SPEC",
        [V("FEGFINAL", flag, is_required=False)],
        is_expert=True,
        is_optional=True,
        info="Sets the final state as a free electron gas final state. By default it is TRLEED final state which is time reverse low energy electron diffraction final state.",
    )


def TASK(task, add=(), *, validators=()):
    """Create the definition of the TASK section of the task input file.

    Parameters
    ----------
    TASK: string
      the default value for the TASK parameter of the resulting section

    Return
    ------
    TASK: InputSectionDefinition
    """
    if isinstance(task, str):
        task = DefKeyword(task)

    return Section("TASK", [
      V(
        "TASK", task, name_in_grammar=False
      ),
      V(
        "HFF",
        False,
        info=(
            "Enable the hyperfine-field calculation. "
            "It is disabled by default for SCF calculations. "
            "This option takes precedence over CONTROL.NOHFF."
        ),
      ),
    ] + list(add), validators=validators)
