"""SCF section and exchange-correlation metadata."""
from functools import partial

from ....common.grammar_types import DefKeyword, Integer, Keyword, Real, SetOf, flag
from ...input_parameters_definitions import InputValueDefinition as V, InputSectionDefinition as Section


# Native keyword: (description, Jacob's ladder, LibXC name).
_XC_FUNCTIONALS = {
    "VWN":    ("Vosko, Wilk, Nusair",       "LDA",     "LDA_C_VWN"),
    "MJW":    ("Moruzzi, Janak, Williams",  "LDA",     "-"),
    "VBH":    ("von Barth, Hedin",          "LDA",     "LDA_C_VBH"),
    "PBE":    ("Perdew, Burke, Ernzerhof GGA", "GGA",  "GGA_X_PBE"),
    "PW92":   ("Perdew, Wang",             "GGA",     "GGA_X_PW91"),
    "EV-GGA": ("Engel and Vosko GGA",      "GGA",     "GGA_X_EV93"),
    "BJ":     ("Becke-Johnson",            "metaGGA", "MGGA_X_BJ06"),
    "MBJ":    ("modified Becke-Johnson",   "metaGGA", "MGGA_X_BJ06"),
}
_XC_INFO = {name: (ladder, libxc) for name, (_, ladder, libxc) in _XC_FUNCTIONALS.items()}


def _xc_field(option, index):
    return _XC_INFO.get(option(), (None, None))[index]


class XCValueDefinition(V):
    def enrich(self, option):
        super().enrich(option)
        option.jacobs_ladder = partial(_xc_field, option, 0)
        option.libxc_name = partial(_xc_field, option, 1)
        option.xc_info = _XC_INFO


def VXC(*, fixed=None):
    choices = {
        name: f"{description} (type: {ladder}, libxc equivalent: {libxc or '-'})"
        for name, (description, ladder, libxc) in _XC_FUNCTIONALS.items()
    }
    return XCValueDefinition(
        "VXC", DefKeyword(choices), fixed_value=fixed, info="Parametrisation of the exchange-correlation potential."
    )


def SCF(*, phagen=False):
    """Create SCF options; PHAGEN retains its less restricted input schema."""
    algorithms = {
        "BROYDEN2": "Broyden's second method",
        "TCHEBY": "Tchebychev mixing",
        "ANDERSON": "Anderson mixing",
    }
    if phagen:
        algorithms["PULAY"] = "Anderson-Pulay mixing"
    real_type = float if phagen else Real(gt=0)
    return Section(
        "SCF",
        [
            VXC(fixed="VWN" if phagen else None),
            V("FULLPOT", flag, False, fixed_value=False if phagen else None,
              info="Non-spherical calculation (full potential) instead of ASA"),
            V("ALG", DefKeyword(algorithms) if phagen else Keyword(algorithms), "BROYDEN2",
              info="Mixing algorithm"),
            V("NITER", int if phagen else Integer(min=1), 200, info="Maximal number of iterations of the SCF cycle"),
            V("MIX", real_type, 0.2, info="Mixing parameter"),
            V("MIXOP", real_type, is_required=False,
              info="Mixing parameter for orbital polarization; if omitted, it need not equal MIX."),
            V("ISTBRY", int if phagen else Integer(min=1), 1, info="Start Broyden after ISTBRY iterations"),
            V("ITDEPT", int if phagen else Integer(min=3, max=40), 40,
              info="Number of previous iterations retained in Broyden/Anderson mixing."),
            V("TOL", real_type, 0.00001, info="Tolerance threshold for the mixing algorithm"),
            V("EFGUESS", float, is_required=False,
              info="Initial Fermi-energy guess in Ry; skips the initial search when building a starting potential, not all later EF updates."),
            V("QION", SetOf(float), is_required=False, info="Guess for the ionic charges Qt for atomic types"),
            V("QIONSCL", float, is_required=False, info="Scaling factor for the initial ionic charges."),
            V("MSPIN", SetOf(float), is_required=False, info="Guess for the magnetic moment μ_{spin,t} for atomic types"),
            V(
                "USEVMATT",
                False,
                info="Set up the starting potential using the original Mattheiss"
                "construction for the potential V instead of the charge density",
            ),
        ],
    )


def SCF_FULLPOT(*, fixed=None, info=None):
    """Minimal SCF section exposing FULLPOT, with ASA as the editable default.

    fixed=False requires ASA, fixed=True requires full potential.
    """
    fullpot = fixed is True
    return Section(
        "SCF",
        [V("FULLPOT", flag, fullpot, fixed_value=fixed, is_always_added=fullpot, info=info)],
        is_optional=not fullpot,
        is_expert=not fullpot,
    )

