"""Shared energy defaults must keep task values, precedence, and copy semantics."""
import pytest
from ase2sprkkr.common.configuration_expressions import Equal, First
from ase2sprkkr.input_parameters.definitions.sections.energy import conditional_energy_parameters

from ase2sprkkr.input_parameters.input_parameters import InputParameters
from ase2sprkkr.input_parameters.definitions.sections import ENERGY, TASK, TAU
from ase2sprkkr.input_parameters.input_parameters_definitions import InputParametersDefinition
from ase2sprkkr.common.warnings import DataValidityError, DataValidityWarning
from ._pytest_helpers import native_parameters


def test_energy_reference_precedence():
    p = native_parameters("ARPES")
    defaults = (-8., 5.)
    p.validate("save")
    assert (p.ENERGY.EMINEV(), p.ENERGY.EMAXEV()) == defaults
    assert p.ENERGY.EMIN() is None
    p.ENERGY.EMIN = .2
    with pytest.raises(DataValidityError, match="must be supplied together"):
        p.validate("save")

    absolute = {"EMIN": .2, "EMAX": .8}
    p.ENERGY.set(absolute)
    source = p.to_string(validate=True)
    assert "EMINEV=" not in source and "EMAXEV=" not in source
    restored = p._definition.read_from_string(source)
    assert (restored.ENERGY.EMIN(), restored.ENERGY.EMAX()) == (.2, .8)
    energy = p.ENERGY
    assert (energy.EMINEV(), energy.EMAXEV()) == (None, None)
    energy.set({"EMIN": None, "EMAX": None})
    assert (energy.EMINEV(), energy.EMAXEV()) == defaults

    energy.set({**absolute, "EMINEV": -3., "EMAXEV": 2.})
    assert (energy.EMINEV(), energy.EMAXEV()) == (-3., 2.)
    with pytest.warns(DataValidityWarning, match="relative energy bounds are present") as warnings:
        p.validate("save")
    assert warnings[0].message.paths == (("ENERGY", "EMIN"), ("ENERGY", "EMAX"))
    energy.EMAX.clear()
    with pytest.warns(DataValidityWarning, match="relative energy bounds are present") as warnings:
        energy.validate("setup")
    assert warnings[0].message.paths == (("ENERGY", "EMIN"),)
    energy.set({"EMIN": None, "EMAX": None, "EMINEV": None, "EMAXEV": None})
    assert (energy.EMINEV(), energy.EMAXEV()) == defaults


@pytest.mark.parametrize("task", ("DOS", "WFPLOT"))
def test_absolute_energy_bounds_are_optional_in_parsed_input(task):
    p = native_parameters(task)
    original = p.to_string()
    omitted = ("EMAX=",) if task == "WFPLOT" else ("EMIN=", "EMAX=")
    lines = original.splitlines()
    missing_bounds = "\n".join(
        line for line in lines if not line.strip().startswith(omitted)
    ) + "\n"
    if task != "WFPLOT":
        assert missing_bounds != original
    restored = p._definition.read_from_string(missing_bounds)

    # Omitting a keyword must not change the Python task defaults or their
    # serialization policy; SPRKKR's native omitted-value behavior is separate.
    for name in ("EMIN", "EMAX"):
        assert restored.ENERGY[name]() == p.ENERGY[name]()
    if task == "WFPLOT":
        assert restored.ENERGY["EMAX"]() == restored.ENERGY.EMIN()
        restored.ENERGY.EMIN.clear()
        restored.ENERGY.EMINEV = -3.0
        assert restored.ENERGY["EMAX"]() is None
        assert restored.ENERGY["EMAXEV"]() == -3.0
        source = restored.to_string(validate=True)
        assert "\tEMINEV=-3.0" in source and "\tEMAXEV=-3.0" in source
        assert "\tEMIN=" not in source and "\tEMAX=" not in source
        parsed = p._definition.read_from_string(source)
        assert parsed.ENERGY.EMINEV() == parsed.ENERGY["EMAXEV"]() == -3.
    else:
        assert restored.to_string() == original
        p.ENERGY.EMINEV = -3.0
        assert p.ENERGY.EMIN() is None
        with pytest.raises(DataValidityError, match="must be supplied together") as error:
            p.validate("setup")
        assert error.value.paths == (("ENERGY", "EMINEV"), ("ENERGY", "EMAXEV"))
        p.ENERGY.EMAXEV = 5.
        p.MODE.MODE = "SP-SREL"
        parsed = p._definition.read_from_string(p.to_string(validate=True))
        assert (parsed.ENERGY.EMINEV(), parsed.ENERGY.EMAXEV()) == (-3., 5.)
        assert parsed.MODE.MODE() == "SP-SREL"
        p.ENERGY.set(EMINEV=None, EMAXEV=None)
        assert p.ENERGY.EMIN() == -.2


def test_energy_bound_presence():
    energy = InputParametersDefinition('energy-test', [
        TASK('DOS'), ENERGY(emin=False, emax=None, emaxev=5.0)]).create_object().ENERGY
    assert "EMIN" not in energy and "EMINEV" not in energy
    assert "EMAX" in energy and "EMAXEV" in energy
    assert energy.EMAX() is None and energy.EMAXEV() == 5.0


def test_relative_defaults_without_absolute_fallback():
    energy = InputParametersDefinition('energy-test', [
        TASK('DOS'), ENERGY(eminev=lambda option: None, emaxev=lambda option: None)
    ]).create_object().ENERGY
    assert energy.EMIN() is None and energy.EMAX() is None


def test_tau_definitions_are_independent():
    first = TAU(bzint="POINTS")
    first["BZINT"].default_value = "cluster"
    second = TAU(bzint="POINTS")
    assert first["BZINT"].default_value == "CLUSTER"
    assert second["BZINT"].default_value == "POINTS"

def test_energy_grid_minimum():
    e = InputParameters.create("SCF").ENERGY
    for grid, minimum in ((2, 4), (3, 2), (4, 4), (6, 4), (9, 3), (10, 12)):
        e.set(GRID=grid, NE=minimum)
        e.validate("setup")
        e.NE.set(minimum - 1)
        with pytest.raises(DataValidityError, match=f"GRID={grid} requires NE>={minimum}"):
            e.validate("setup")


def test_split_energy_grid_combination():
    e = InputParameters.create("SCF").ENERGY
    e.SPLITSS = True
    for grid, ne in ((5, [30, 50]), (3, 30), ([5, 8], 30), ([8, 3], 30)):
        e.set(GRID=grid, NE=ne)
        e.validate("setup")
    for grid, ne, index in (([5, 3], [20, 1], 1), ([5, 3], [1], 0), ([3], [20, 1], 1)):
        e.set(GRID=grid, NE=ne)
        with pytest.raises(DataValidityError, match="GRID=3 requires NE>=2") as exc:
            e.validate("setup")
        assert exc.value.paths == (("ENERGY", "NE", index),)
        assert f"ENERGY.GRID[{min(1, len(grid) - 1)}]" in str(exc.value)
        assert f"ENERGY.NE[{index}]" in str(exc.value)
        e.NE = 20
        e.validate("setup")
    for grid in (8, [8, 5]):
        e.set(GRID=grid, NE=30)
        with pytest.raises(DataValidityError, match="SPLITSS requires GRID=5"):
            e.validate("setup")


@pytest.mark.parametrize("task,control,invalid", [
    ("DOS", {"RDTAU": True}, True),
    ("MECHECK", {"RDTAU": True}, False),
    ("MECHECK", {"TEST": 2}, True),
])
def test_split_grid_diagnostic_depends_on_initialization(task, control, invalid):
    p = InputParameters.create(task)
    p.CONTROL.set(control, unknown="add")
    e = p.ENERGY
    e.set(GRID=8, NE=30, SPLITSS=True)
    if invalid:
        with pytest.raises(DataValidityError, match="SPLITSS requires GRID=5"):
            e.validate("setup")
    else:
        assert not e.validate("setup", report_invalid="ignore")


def test_split_energy_control_flags():
    p = InputParameters.create("SCF")
    assert not p.has_separate_single_site_energy_contour()
    p.ENERGY.set(GRID=[5, 3], NE=30, SPLITSS=True)
    p.ENERGY.validate("setup")
    assert p.has_separate_single_site_energy_contour()
    p.CONTROL.FSOHFF = True
    p.ENERGY.SPLITSS = False
    assert p.has_separate_single_site_energy_contour()
    p.ENERGY.validate("setup")
    p.CONTROL.FSOHFF = False
    assert not p.has_separate_single_site_energy_contour()
    with pytest.raises(DataValidityError, match="requires exactly one value without SPLITSS"):
        p.ENERGY.validate("setup")
    p.ENERGY.set(GRID=5, NE=[30, 50])
    with pytest.raises(DataValidityError, match="requires exactly one value without SPLITSS"):
        p.ENERGY.validate("setup")
    p.ENERGY.NE = 30
    p.ENERGY.validate("setup")


def test_combined_energy_grid_roundtrip():
    p = native_parameters("SCF")
    e = p.ENERGY
    e.set(GRID=11, NE3=12, NE5=20, E53=.4)
    e.validate("setup")
    source = p.to_string()
    assert "NE3=12" in source and "NE5=20" in source and "E53=" in source
    assert "NE=" not in source
    restored = p._definition.read_from_string(source)
    assert (restored.ENERGY.NE3(), restored.ENERGY.NE5(), restored.ENERGY.E53()) == (12, 20, pytest.approx(.4))
    for name in ("NE3", "NE5", "E53"):
        value = e[name]()
        e[name].clear()
        with pytest.raises(DataValidityError, match=name):
            e.validate("setup")
        e[name].set(value)
    for name, value in (("NE3", 1), ("NE5", 0)):
        with pytest.raises(DataValidityError):
            e[name].set(value)
    e.GRID.set(5)
    e.NE.set(44)
    e.GRID.set(11)
    assert e.NE3() == 12 and e.NE5() == 20
    e.GRID.set(5)
    assert e.NE().tolist() == [44]

    for grid, split in ((11, "ENERGY.SPLITSS"), (11, "CONTROL.FSOHFF"),
                        ([11, 5], None), ([5, 11], "ENERGY.SPLITSS")):
        e.GRID.set(grid)
        if split:
            p.set({split: True})
        errors = e.validate("setup", report_invalid="ignore")
        error = next(err for err in errors if "GRID=11 requires a single energy contour" in str(err))
        assert error.paths == (("ENERGY", "GRID"),) + ((tuple(split.split(".")),) if split else ())
        if split:
            p.set({split: False})
    e.GRID = 11
    with pytest.warns(DataValidityWarning, match=r"ENERGY\.NE is inactive"):
        e.validate("setup")


def test_combined_energy_grid_bounds():
    p = native_parameters("JALF")
    e = p.ENERGY
    e.set(GRID=11, NE3=12, NE5=20, EMIN=-.2, EMAX=.6, E53=.4)
    p.SITES.NL = 2
    with pytest.raises(DataValidityError, match="three channels"):
        p.validate("save")
    p.SITES.NL = 3
    p.validate("save")
    for value in (-.3, .7):
        e.E53 = value
        with pytest.raises(DataValidityError, match="EMIN < E53 < EMAX"):
            e.validate("setup")
    e.set(E53=.4, EMIN=.5, EMINEV=-5., EMAXEV=0.)
    with pytest.warns(DataValidityWarning, match="relative energy bounds are present"):
        e.validate("setup")


def test_single_energy_contour():
    p = InputParameters.create("PHAGEN")
    for name, value in (("GRID", [5, 5]), ("NE", [20, 20])):
        with pytest.raises(DataValidityError):
            p.ENERGY[name].set(value)
    for names in (("ENERGY.SPLITSS",), ("ENERGY.SPLITSS", "CONTROL.FSOHFF"),
                  ("CONTROL.FSOHFF",)):
        p.set({"ENERGY.SPLITSS": "ENERGY.SPLITSS" in names,
               "CONTROL.FSOHFF": "CONTROL.FSOHFF" in names})
        with pytest.raises(DataValidityError, match="requires a single energy contour") as exc:
            p.ENERGY.validate("setup")
        assert exc.value.paths == tuple(tuple(name.split(".")) for name in names)
    p.CONTROL.FSOHFF = False
    p.ENERGY.validate("setup")


def test_restricted_energy_grid_choices():
    e = InputParametersDefinition("energy-test", [
        TASK("DOS"), ENERGY(grid=3, allowed_grids=(3, 11))]).create_object().ENERGY
    e.GRID.set(["STRAIGHT"])
    assert e.GRID().tolist() == ["3"]
    with pytest.raises(DataValidityError):
        e.GRID.set(5)
    e.set(GRID=11, NE3=12, NE5=20, E53=.1)
    e.validate("setup")


def test_restricted_mode_and_bzint_defaults():
    p = InputParameters.create("CHI")
    p.MODE.MODE.set("FREL")
    assert p.MODE.MODE() == "FREL"
    assert p.MODE.MODE.is_set()
    p.MODE.MODE.clear()
    assert p.MODE.MODE() == "FREL" and not p.MODE.MODE.is_set()
    assert p.TAU.BZINT() == "POINTS"
    p.CONTROL.POTFIL = "Fe.pot"
    source = p.to_string().replace("BZINT=POINTS", "")
    assert p._definition.read_from_string(source).TAU.BZINT() == "POINTS"
    p.TAU.CLUSTER = True
    with pytest.raises(DataValidityError, match="TAU.BZINT"):
        p.TAU.validate("setup")
    p.TAU.BZINT = "POINTS"
    p.TAU.validate("setup")


@pytest.mark.parametrize("task,selector,active,inactive", [
    ("MECHECK", "INITIALSTATE", "CORE", "BAND"),
    ("WFPLOT", "STATE", "BAND", "CORE"),
    ("TUTORIAL", "TUT-TASK", "DOS-SS", "YLM"),
])
@pytest.mark.filterwarnings("ignore:^MECHECK BAND uses TASK.ERYDI:ase2sprkkr.common.warnings.DataValidityWarning")
def test_optional_energy_mesh(task, selector, active, inactive):
    p = native_parameters(task)
    e = p.ENERGY
    p.TASK[selector].set(inactive)
    assert "ImE=" not in p.to_string(validate=True)
    assert not e["EMIN"].is_allowed()
    p.TASK[selector].set(active)
    assert e.ImE.is_allowed()
    p.TASK[selector].set(inactive)
    p.CONTROL.set({"TEST": 2}, unknown="add")
    # INITVAR resets RUNELOOP for non-DOS/GEN tutorial branches.
    assert e["ImE"].is_allowed() == (task != "TUTORIAL")
    p.CONTROL["TEST"].remove()
    assert not e["ImE"].is_allowed()

    # Explicit native values survive even in initialization-only modes.
    if task == "MECHECK":
        e["ImE"].set(.025)
        restored = p._definition.read_from_string(p.to_string(validate=True))
        assert restored.ENERGY.ImE() == .025
        e.ImE.clear()
        assert not e["ImE"].is_allowed()


def test_auxiliary_energy_mesh():
    p = InputParameters.create("MECHECK")
    e = p.ENERGY
    p.TAU.BZINT = "WEYL"
    assert not e["EMIN"].is_allowed()
    p.MODE.LLOYD = True
    assert e.EMIN.is_allowed()
    p.MODE.LLOYD = False
    for name, value in (("WRNOS", True), ("POTFIX", 0.0), ("TEST", 5)):
        p.CONTROL.set({name: value}, unknown="add")
        assert e.EMIN.is_allowed()
        p.CONTROL[name].remove()
        assert not e["EMIN"].is_allowed()


def test_conditional_energy_parameters_with_fixed_value():
    energy = ENERGY(emax=None, grid=5, allowed_grids=(3, 5, 11))
    energy["ImE"].fixed_value = .01
    conditional_energy_parameters(energy, Equal(First("ENERGY.GRID"), "3"))
    definition = InputParametersDefinition("energy-test", [TASK("DOS"), energy])

    e = definition.create_object().ENERGY
    assert e.ImE() == .01
    assert not e["EMIN"].is_allowed()
    e.GRID.set(11)
    assert e.EMIN.is_allowed()
