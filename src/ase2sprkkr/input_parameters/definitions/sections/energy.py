"""ENERGY section, energy bounds and mesh validation."""
from functools import partial

from ....common.configuration_definitions import Switch, switch
from ....common.configuration_expressions import And, Equal, ErrorIf, First, Greater, If, In, IsSet, Or, Value
from ....common.grammar_types import SetOf, Energy, Integer, Keyword, flag
from ....common.warnings import DataValidityError, DataValidityWarning, only_complete
from ...input_parameters_definitions import InputValueDefinition as V, InputSectionDefinition as Section


_GRID_TYPES = {
    0: 'only real energies -- Gauss integration mesh',
    1: 'only real energies -- equidistant path',
    2: 'rectangular complex path',
    3: 'straight complex path parallel to real axis',
    4: 'rectangular complex grid, return to real axis on log scale',
    5: 'arc in the complex plane',
    6: 'standard X-ray mesh from E_Fermi to 3.5 Ry',
    7: 'X-ray mesh',
    8: 'arc in the complex plane (logarithmic)',
    9: "arc in the complex plane (Akai's scheme)",
    10: 'ellipse in the complex plane',
    11: "semicircle (5) plus straight line (3)",
}
_GRID_ALIASES = {'REAL': 1, 'RECTANG': 2, 'STRAIGHT': 3, 'RECT-LOG': 4, 'ARC': 5, 'XAS': 6, 'XMOD': 7}


def ENERGY(*, emin=..., emax=..., eminev=None, emaxev=None,
           grid=5, ne=32, ime=0.0, ne_min=1, ne_max=None,
           allowed_grids=range(11),
           allow_single_point=False, single_contour=False,
           split_grid_condition=True,
           add=()):
    """Define the ENERGY section for a task.

    Parameters
    ----------
    emin, emax : float, callable, None or False, optional
        Default absolute bounds in Ry. None leaves the default unset;
        False omits the corresponding absolute/relative pair.
        If unspecified, emin defaults to -0.2 and emax is omitted,
        unless the corresponding relative default is supplied.
    eminev, emaxev : float or callable, optional
        Default bounds relative to the Fermi level, in eV.
        Callables for either representation receive the bound option.
    grid, ne : int, sequence of int or callable, optional
        Default grid type and number of energy points.
    ime : float or callable, optional
        Default imaginary energy in Ry.
        Callables for grid, ne and ime receive the corresponding option.
    ne_min, ne_max : int or None, optional
        Inclusive bounds on the number of points per contour (NE).
    allowed_grids : iterable of int, optional
        Restricts the available grid types. To fix GRID, assign its
        definition's fixed_value after constructing the section.
        GRID defaults to 5 (arc contour); specify grid explicitly for other
        contours. Explicit grid=None leaves the default unset.
        The default choices are 0 through 10; GRID=11 uses NE3, NE5 and E53
        instead of NE.
    allow_single_point : bool, optional
        Permit NE=1 on GRID=3, where the integration weight is zero.
    single_contour : bool, optional
        Allow exactly one GRID and NE value and disallow SPLITSS.
    split_grid_condition : bool or callable, optional
        Apply the SPLITSS contour geometry constraint only when this holds.
        Other energy mesh validations are unaffected.
    add : iterable of definitions, optional
        Additional section members.

    Notes
    -----
    An explicit absolute bound suppresses its relative default. An effective
    relative bound suppresses its absolute default. Supply default bounds
    through this factory to retain these rules. Explicit values in both
    representations are preserved; the complete relative pair takes precedence
    in standard native energy initialization.

    With SPLITSS, GRID and NE may each contain one value (reused for both
    contours) or two. Specify a second count of 200 rather than the native
    shorthand of zero.
    """
    allowed_grids = tuple(allowed_grids)
    max_length = 1 if single_contour else 2
    parameters = _energy_parameters(emin, emax, eminev, emaxev, ime)

    validators = []
    if any(p.name in ("EMINEV", "EMAXEV") for p in parameters):
        validators.append(_validate_energy_reference)
    validators.append(partial(_validate_energy_mesh, allow_single_point=allow_single_point,
                              single_contour=single_contour))

    return Section("ENERGY", [
        *parameters,
        V("SPLITSS", flag, False,
          info="Evaluate single-site contributions on a separate energy contour. GRID and NE each accept one value (used twice) or two values.",
          description="Enabled automatically for COMPTON and when CONTROL.FSOHFF is set."),
        _grid_definition(grid, allowed_grids, max_length, split_grid_condition),
        *_energy_points(ne, ne_min, ne_max, max_length, allowed_grids),
        *add,
    ], validators=validators)


def _energy_parameters(emin, emax, eminev, emaxev, ime):
    if emin is ...:
        emin = -0.2 if eminev is None else None
    if emax is ...:
        emax = False if emaxev is None else None

    parameters = []
    if emin is not False:
        parameters.extend(_energy_bound("EMIN", emin, eminev, "Lower energy bound"))
    if emax is not False:
        parameters.extend(_energy_bound("EMAX", emax, emaxev, "Upper energy bound"))
    parameters.append(V("ImE", Energy(), ime))
    return parameters


def _energy_bound(name, absolute_default, relative_default, info):
    """Define a paired absolute/relative bound with task-specific defaults.

    Either default may be a top-level callable accepting its Option. Shared
    precedence and validation are independent of the task's numerical values.
    Both absolute bounds are optional in the native input: when omitted,
    SPRKKR uses its task-specific or Fermi-energy fallback.
    """
    if absolute_default is not None:
        absolute_default = If(IsSet(f"ENERGY.{name}EV", allow_dangerous=True), None, absolute_default)
    if relative_default is not None:
        relative_default = If(IsSet(f"ENERGY.{name}", explicit=True, allow_dangerous=True), None, relative_default)
    return [
        V(name, float, absolute_default, is_optional=True,
          info=f"{info} in Ry. When both relative bounds (EMINEV and EMAXEV) "
               "are supplied, they take precedence in standard energy initialization."),
        V(name + "EV", float, relative_default, is_optional=True,
          info=f"{info} in eV relative to the Fermi level. "
               "The relative bounds EMINEV and EMAXEV are used as a pair."),
    ]


def _grid_definition(grid, allowed_grids, max_length, split_grid_condition):
    grids = {key: _GRID_TYPES[key] for key in allowed_grids}
    aliases = {key: str(value) for key, value in _GRID_ALIASES.items() if value in grids}
    definition = V(
        "GRID", SetOf(Keyword(grids, aliases=aliases), min_length=1, max_length=max_length),
        grid, is_required=True, info="Type of energy contour.",
    )
    if max_length > 1:
        definition.validators = (ErrorIf(
            And(split_grid_condition, _invalid_split_contour_geometry),
            "SPLITSS requires GRID=5 for the first contour or GRID=3 for the second.",
        ),)
    return definition


def _energy_points(ne, ne_min, ne_max, max_length, allowed_grids):
    ne = V("NE", SetOf(Integer(min=ne_min, max=ne_max), min_length=1, max_length=max_length),
           ne, is_required=True, info="Number of energy points.")

    if 11 in allowed_grids:
        return switch(GRID_11, {
            False: ne,
            True: [
                V("NE3", Integer(min=2), is_required=True,
                  info="Number of points on the straight part of GRID=11."),
                V("NE5", Integer(min=1), is_required=True,
                  info="Number of Gauss-Legendre points on the semicircle of GRID=11."),
                V("E53", float, is_required=True,
                  info="Absolute real energy (Ry) joining the semicircle and the straight path. Keep it between EMIN and EMAX (the evolving Fermi energy in SCF)."),
            ],
        })
    return (ne,)


@only_complete
def _validate_energy_reference(section):
    """Validate energy-reference precedence in INIT_MOD_ENERGY."""
    if section._parent.get("TASK.INPVER", unknown=None, default=None) == 0:
        return

    def present(name):
        return name in section and section[name].is_allowed() and section[name]() is not None

    relative = sum(present(name) for name in ("EMINEV", "EMAXEV"))
    if relative == 1:
        return DataValidityError(
            "ENERGY.EMINEV and ENERGY.EMAXEV must be supplied together. "
            "Use absolute energy for tasks without both relative bounds.",
            paths=[f"ENERGY.{name}" for name in ("EMINEV", "EMAXEV") if name in section],
        )
    if relative == 2:
        absolute = [("ENERGY", name) for name in ("EMIN", "EMAX") if present(name)]
        if absolute:
            return DataValidityWarning(
                "Both absolute and relative energy bounds are present; "
                "EMINEV and EMAXEV take precedence over EMIN and EMAX.",
                paths=absolute,
            )


def _invalid_split_contour_geometry(option):
    grids = option(allow_dangerous=False)
    if grids is None or not len(grids) or "11" in grids:
        return False
    return (
        grids[0] != "5"
        and grids[-1] != "3"
        and option._root.has_separate_single_site_energy_contour()
    )


def _validate_energy_mesh(section, why, *, allow_single_point=False, single_contour=False):
    """Validate the structure and minimum sizes of native energy contours."""
    if why == "set":
        return
    grids = section.GRID(allow_dangerous=False)
    if grids is None or not len(grids):
        return
    split_paths = section._root.separate_single_site_energy_contour_paths()
    split = bool(split_paths)
    if "11" in grids:
        if split or len(grids) != 1:
            yield DataValidityError("GRID=11 requires a single energy contour without SPLITSS.",
                                    paths=["ENERGY.GRID", *split_paths])
        else:
            yield from _validate_e53(section)
        return

    if split and single_contour:
        yield DataValidityError("This task requires a single energy contour without SPLITSS.",
                                paths=split_paths)
        return

    counts = section.NE(allow_dangerous=False)
    if counts is None or not len(counts):
        return

    if not split and not single_contour and why in ("setup", "save"):
        for name, values in (("GRID", grids), ("NE", counts)):
            if len(values) != 1:
                yield DataValidityError(f"ENERGY.{name} requires exactly one value without SPLITSS.",
                                        path=f"ENERGY.{name}")
    # GRID=3 has zero integration weights for NE=1, but is valid for point tasks.
    minimum = {"2": 4, "3": 1 if allow_single_point else 2, "4": 4,
               "6": 4, "9": 3, "10": 12}
    # Native SPLITSS repeats the last supplied value in either array.
    indices = [(0, 0)]
    if split and (len(grids) > 1 or len(counts) > 1):
        indices.append((len(grids) - 1, len(counts) - 1))
    for grid_index, ne_index in indices:
        grid = grids[grid_index]
        required = minimum.get(grid, 1)
        if counts[ne_index] < required:
            yield DataValidityError(
                f"GRID={grid} requires NE>={required} "
                f"(ENERGY.GRID[{grid_index}], ENERGY.NE[{ne_index}]).",
                path=("ENERGY", "NE", ne_index),
            )


def _validate_e53(section):
    """Compare E53 only with known absolute bounds."""
    e53 = section.E53(allow_dangerous=False)
    if e53 is None:
        return

    def absolute_bound(name):
        relative = name + "EV"
        if name in section and (relative not in section or section[relative]() is None):
            return section[name](allow_dangerous=False)

    emin, emax = absolute_bound("EMIN"), absolute_bound("EMAX")
    if (emin is not None and not emin < e53) or (emax is not None and not e53 < emax):
        yield DataValidityError("GRID=11 requires EMIN < E53 < EMAX for known absolute bounds.",
                                path="ENERGY.E53")


# NE is an array; these tasks use its first contour.
ENERGY_NE_GT_ONE = Greater(First("ENERGY.NE"), 1)
GRID_11 = Equal(First("ENERGY.GRID"), "11")

RUNELOOP = Or(Value("CONTROL.RUNELOOP"), In("CONTROL.TEST", (2, 3)))

# Keep energy parameters available when KKRGEN needs an auxiliary energy
# mesh, even if the selected task does not use it directly.
# Lloyd's free-electron poles also depend on EMAX; WRNOS, POTFIX and TEST=5
# enable Lloyd in the native code.
AUXILIARY_MESH = Or(
    RUNELOOP,
    Value("MODE.LLOYD"),
    Value("CONTROL.WRNOS"),
    IsSet("CONTROL.POTFIX", explicit=True, allow_dangerous=True),
    Equal("CONTROL.TEST", 5),
)


def conditional_energy_parameters(energy, condition):
    """Disable unused energy bounds and ImE for the selected task mode.

    Keep them enabled if condition holds, GRID=11 is selected, or any of
    them is explicitly set. Fixed options stay outside the switch. GRID and
    energy-point options are unaffected.
    Apply after customizing the section and before attaching it to the input
    definition.
    """
    names = tuple(
        name for name in ("EMIN", "EMINEV", "EMAX", "EMAXEV", "ImE")
        if name in energy and energy[name].is_fixed is not True
    )
    if not names:
        return
    enabled = Or(
        condition, GRID_11,
        *(IsSet("ENERGY." + name, explicit=True, allow_dangerous=True) for name in names),
    )
    control = Switch(enabled, {True: names, False: ()})
    energy[control.name] = control
