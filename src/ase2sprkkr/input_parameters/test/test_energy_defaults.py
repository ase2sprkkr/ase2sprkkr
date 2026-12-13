"""Shared energy defaults must keep task values, precedence, and copy semantics."""
from io import StringIO
import pickle

import pytest

from ase2sprkkr.input_parameters.input_parameters import InputParameters
from ase2sprkkr.input_parameters.definitions.sections import ENERGY, TASK, TAU
from ase2sprkkr.input_parameters.input_parameters_definitions import InputParametersDefinition
from ase2sprkkr.common.warnings import DataValidityError, DataValidityWarning
from ase2sprkkr.common.dangerous_values import DangerousValue


@pytest.mark.parametrize("native, defaults", [(False, (-6., 4.)), (True, (-8., 5.))])
def test_energy_reference_precedence(native, defaults):
    if native:
        p = InputParameters.create("arpes")
        p.CONTROL.POTFIL = "Fe.pot"
        p.validate("save")
    else:
        definition = InputParametersDefinition('energy-test', [
            TASK('DOS'), ENERGY(emin=.1, eminev=-6., emax=.7, emaxev=4.,
                                emin_info='Minimum', emax_info='Maximum')])
        p = definition.create_object()
        copied = definition.copy().create_object()
        assert (copied.ENERGY.EMINEV(), copied.ENERGY.EMAXEV()) == defaults

    assert (p.ENERGY.EMINEV(), p.ENERGY.EMAXEV()) == defaults
    assert p.ENERGY.EMIN() is None
    if native:
        assert p.ENERGY.EMAX() is None
        for name in ("EMIN", "EMAX"):
            p.ENERGY[name].set(.2)
            with pytest.raises(DataValidityError, match="must be supplied together"):
                p.validate("save")
            p.ENERGY[name].clear()

    absolute = {"EMIN": .2, "EMAX": .8}
    p.ENERGY.set(absolute)
    candidates = [p, p.copy(copy_values=True), pickle.loads(pickle.dumps(p))]
    if native:
        source = p.to_string(validate=True)
        assert "EMINEV=" not in source and "EMAXEV=" not in source
        restored = InputParameters.create("arpes")
        restored.read_from_file(StringIO(source))
        candidates.append(restored)
    for candidate in candidates:
        energy = candidate.ENERGY
        assert (energy.EMINEV(), energy.EMAXEV()) == (None, None)
        assert (energy.EMIN(), energy.EMAX()) == (.2, .8)
        if native:
            candidate.validate("save")
        energy.set({"EMIN": None, "EMAX": None})
        assert (energy.EMINEV(), energy.EMAXEV()) == defaults
        energy.set({**absolute, "EMINEV": -3., "EMAXEV": 2.})
        assert (energy.EMINEV(), energy.EMAXEV()) == (-3., 2.)
        if native:
            candidate.validate("save")
        energy.set({"EMIN": None, "EMAX": None, "EMINEV": None, "EMAXEV": None})
        assert (energy.EMINEV(), energy.EMAXEV()) == defaults


@pytest.mark.parametrize("task", ("DOS", "XAS", "WFPLOT"))
def test_absolute_energy_bounds_are_optional_in_parsed_input(task):
    p = InputParameters.create(task)
    p.CONTROL.POTFIL = "Fe.pot"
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
        restored.ENERGY.EMINEV = -3.0
        assert restored.ENERGY["EMAX"]() is None
        assert restored.ENERGY["EMAXEV"]() == -3.0
        restored.ENERGY.validate("setup")
    else:
        assert restored.to_string() == original
    if task == "DOS":
        p.ENERGY.EMINEV = -3.0
        with pytest.raises(DataValidityError, match="must be supplied together") as error:
            p.validate("setup")
        assert error.value.paths == (("ENERGY", "EMIN"),)
        p.ENERGY.EMINEV.clear()
        p.ENERGY.SPLITSS = True
        p.validate("setup")
        p.ENERGY.NE.set([32, 32])
        p.ENERGY.GRID.set(DangerousValue(3, validate=False))
        p.ENERGY.validate("setup")
        p.ENERGY.GRID.set([3, 3])
        p.validate("setup")


@pytest.mark.parametrize("relative", [None, 5.0])
def test_energy_bound_presence_and_single_point_mesh(relative):
    definition = InputParametersDefinition('energy-test', [
        TASK('DOS'), ENERGY(emin=False, emax=None, grid=0, ne=1)
        if relative is None else ENERGY(emin=False, emaxev=relative, grid=0, ne=1)])
    energy = definition.create_object().ENERGY
    assert "EMIN" not in energy and "EMINEV" not in energy
    assert "EMAX" in energy and "EMAXEV" in energy
    assert energy.EMAX() is None and energy.EMAXEV() == relative
    assert definition["ENERGY"]["EMAX"].default_value is None
    assert definition["ENERGY"]["EMAX"].is_optional
    assert energy.NE().tolist() == [1]
    with pytest.raises(DataValidityError):
        energy.NE.set(0)


def test_relative_defaults_without_absolute_fallback():
    energy = InputParametersDefinition('energy-test', [
        TASK('DOS'), ENERGY(eminev=lambda option: None, emaxev=lambda option: None)
    ]).create_object().ENERGY
    assert energy.EMIN() is None and energy.EMAX() is None
    for kwargs in ({"emin": False, "eminev": -8.}, {"emax": False, "emaxev": 5.}):
        with pytest.raises(ValueError):
            ENERGY(**kwargs)
    with pytest.raises(KeyError):
        ENERGY(initializes_contour="unknown")


def test_tau_definitions_are_independent():
    first = TAU(bzint="POINTS")
    first["BZINT"].default_value = "cluster"
    second = TAU(bzint="POINTS")
    assert first["BZINT"].default_value == "CLUSTER"
    assert second["BZINT"].default_value == "POINTS"

@pytest.mark.parametrize("grid, minimum", [(0, 1), (1, 1), (2, 4), (3, 2),
    (4, 4), (5, 1), (6, 4), (7, 1), (8, 1), (9, 3), (10, 12)])
def test_energy_grid_minimum(grid, minimum):
    p = InputParametersDefinition('energy-test', [
        TASK('DOS'), ENERGY(grid=grid, ne=minimum)]).create_object()
    p.ENERGY.validate("setup")
    if minimum > 1:
        p.ENERGY.NE.set(minimum - 1)
        with pytest.raises(DataValidityError, match=f"GRID={grid} requires NE>={minimum}"):
            p.ENERGY.validate("setup")


@pytest.mark.parametrize("task", ["WFPLOT", "MEPLOT", "MECHECK", "T1", "BSFKK"])
def test_single_energy_point_exception(task):
    p = InputParameters.create(task)
    p.ENERGY.GRID.set(3)
    p.ENERGY.NE.set(1)
    p.ENERGY.validate("setup")


@pytest.mark.parametrize("grid,ne,index", [([5, 3], [20, 1], 1),
                                               ([5, 3], [1], 0), ([3], [20, 1], 1)])
def test_energy_mesh_minimum_applies_to_second_contour(grid, ne, index):
    e = InputParameters.create("SCF").ENERGY
    e.set(GRID=grid, NE=ne, SPLITSS=True)
    with pytest.raises(DataValidityError, match="GRID=3 requires NE>=2") as exc:
        e.validate("setup")
    assert exc.value.paths == (("ENERGY", "NE", index),)
    assert f"ENERGY.GRID[{min(1, len(grid) - 1)}]" in str(exc.value)
    assert f"ENERGY.NE[{index}]" in str(exc.value)
    e.NE.set(20)
    e.validate("setup")


@pytest.mark.parametrize("grid,ne,valid", [
    (5, 30, True), (3, 30, True), ([5, 3], 30, True), (5, [30, 50], True),
    ([5, 8], 30, True), ([8, 3], 30, True), (8, 30, False), ([8, 5], 30, False),
])
def test_split_energy_grid_combination(grid, ne, valid):
    e = InputParameters.create("SCF").ENERGY
    e.set(GRID=grid, NE=ne, SPLITSS=True)
    assert len(e.GRID()) == (len(grid) if isinstance(grid, list) else 1)
    assert len(e.NE()) == (len(ne) if isinstance(ne, list) else 1)
    if valid:
        e.validate("setup")
    else:
        with pytest.raises(DataValidityError, match="SPLITSS requires GRID=5"):
            e.validate("setup")


@pytest.mark.parametrize("task,control,invalid", [
    ("DOS", {}, True),
    ("DOS", {"RDTAU": True}, True),
    ("APS", {}, False),
    ("APS", {"RDTAU": True}, True),
    ("APS", {"RUNELOOP": True}, True),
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


@pytest.mark.parametrize("task", ["SOCPAR", "PSHIFT", "FSCAT"])
def test_split_disabled_for_single_site_diagnostics(task):
    p = InputParameters.create(task)
    e = p.ENERGY
    with pytest.raises((DataValidityError, ValueError)):
        e.SPLITSS.set(True)
    assert not e.SPLITSS()
    p.CONTROL.FSOHFF = True
    e.set(GRID=[1, 2], NE=[300, 1])
    errors = e.validate("setup", report_invalid="ignore")
    assert len(errors) == 1
    assert "requires a single energy contour" in str(errors[0])


@pytest.mark.parametrize("task", ["JXC", "CHI", "CHILANDAU", "NUCSSCPL", "POSANI",
                                  "POSANITAU", "GILBERT", "STONER", "OPTABS",
                                  "BSDOSIJ", "CHIXAS", "POSANIPREP", "T1"])
def test_single_contour_tasks_reject_implicit_split(task):
    p = InputParameters.create(task)
    p.CONTROL.FSOHFF = True
    with pytest.raises(DataValidityError, match="requires a single energy contour"):
        p.ENERGY.validate("setup")


def test_split_energy_control_flags():
    p = InputParameters.create("SCF")
    assert "SPLITSS" not in p.CONTROL
    p.CONTROL.FSOHFF = True
    p.ENERGY.set(GRID=[5, 3], NE=30)
    p.ENERGY.validate("setup")


@pytest.mark.parametrize("task", ["SCF", "PHAGEN", "TORQUE", "JALF", "JORB"])
def test_combined_energy_grid_roundtrip(task):
    p = InputParameters.create(task)
    p.CONTROL.POTFIL = "Fe.pot"
    e = p.ENERGY
    e.set(GRID=11, NE3=12, NE5=20, E53=.4)
    assert not e["NE"].is_allowed()
    e.validate("setup")
    source = p.to_string()
    assert "NE3=12" in source and "NE5=20" in source and "E53=" in source
    assert "NE=" not in source
    restored = p._definition.read_from_string(source)
    assert (restored.ENERGY.NE3(), restored.ENERGY.NE5(), restored.ENERGY.E53()) == (12, 20, pytest.approx(.4))
    e.GRID.set(5)
    assert e.NE.is_allowed() and not e["NE3"].is_allowed()
    e.NE.set(44)
    e.GRID.set(11)
    assert e.NE3() == 12 and e.NE5() == 20
    e.GRID.set(5)
    assert e.NE().tolist() == [44]


def test_dangerous_grid_does_not_select_combined_contour():
    e = InputParameters.create("SCF").ENERGY
    e.GRID.set(DangerousValue(["11"], validate=False))
    assert e.NE.is_allowed() and not e["NE3"].is_allowed()


@pytest.mark.parametrize("name", ["NE3", "NE5", "E53"])
def test_combined_energy_grid_requires_all_parameters(name):
    e = InputParameters.create("SCF").ENERGY
    e.set(GRID=11, NE3=12, NE5=20, E53=.4)
    e[name].clear()
    with pytest.raises(DataValidityError, match=name):
        e.validate("setup")


@pytest.mark.parametrize("name,value", [("NE3", 1), ("NE5", 0)])
def test_combined_energy_grid_minimum(name, value):
    e = InputParameters.create("SCF").ENERGY
    e.GRID.set(11)
    with pytest.raises(DataValidityError):
        e[name].set(value)


@pytest.mark.parametrize("grid,split", [(11, "ENERGY.SPLITSS"), (11, "CONTROL.FSOHFF"),
                                         ([11, 5], None), ([5, 11], "ENERGY.SPLITSS")])
def test_combined_energy_grid_cannot_be_split(grid, split):
    p = InputParameters.create("SCF")
    e = p.ENERGY
    e.GRID.set(grid)
    if split:
        p.set({split: True})
    if e["NE3"].is_allowed():
        e.set(NE3=12, NE5=20, E53=.4)
    errors = e.validate("setup", report_invalid="ignore")
    assert any("GRID=11 requires a single energy contour" in str(err) for err in errors)


@pytest.mark.parametrize("task", ["BSFEK", "BSFKK", "DOS", "TDOBS", "JXC", "FMAG",
                                  "CHI", "CHILANDAU", "COMPTON", "SIGMA", "XAS", "T1"])
def test_combined_energy_grid_requires_task_opt_in(task):
    e = InputParameters.create(task).ENERGY
    assert "NE3" not in e and "NE5" not in e and "E53" not in e
    with pytest.raises(DataValidityError):
        e.GRID.set(11)


@pytest.mark.parametrize("e53", [-.3, .7])
def test_combined_energy_grid_absolute_bounds(e53):
    e = InputParameters.create("JALF").ENERGY
    e.set(GRID=11, NE3=12, NE5=20, EMIN=-.2, EMAX=.6, E53=e53)
    with pytest.raises(DataValidityError, match="EMIN < E53 < EMAX"):
        e.validate("setup")


def test_combined_energy_grid_relative_bounds_are_not_absolute():
    e = InputParameters.create("JALF").ENERGY
    e.set(GRID=11, NE3=12, NE5=20, E53=.4,
          EMIN=.5, EMAX=.6, EMINEV=-5., EMAXEV=0.)
    e.validate("setup")


@pytest.mark.parametrize("task", ["ARPES", "AIPES", "BAND", "CLPES", "SPLEED"])
def test_spec_energy_mesh(task):
    p = InputParameters.create(task)
    e = p.ENERGY
    assert e.GRID().tolist() == ["1"]
    with pytest.raises((DataValidityError, ValueError)):
        e.GRID.set(3)
    for name in ("ENERGY.SPLITSS", "CONTROL.FSOHFF"):
        p.set({name: True})
        with pytest.raises(DataValidityError, match="requires a single energy contour"):
            e.validate("setup")
        p.set({name: False})


@pytest.mark.parametrize("grid,ne", [([5, 3], [30]), ([5], [30, 50]), ([5, 3], [30, 50])])
def test_unsplit_energy_requires_one_value(grid, ne):
    e = InputParameters.create("SCF").ENERGY
    e.set(GRID=grid, NE=ne)
    with pytest.raises(DataValidityError, match="requires exactly one value without SPLITSS"):
        e.validate("setup")
    e.set(GRID=5, NE=30)
    e.validate("setup")


@pytest.mark.parametrize("name,value,message", [
    ("ENERGY.GRID", [5, 5], "requires exactly one value without SPLITSS"),
    ("ENERGY.NE", [20, 20], "requires exactly one value without SPLITSS"),
    ("ENERGY.SPLITSS", True, "requires a single energy contour"),
    ("CONTROL.FSOHFF", True, "requires a single energy contour"),
])
def test_single_energy_contour(name, value, message):
    p = InputParameters.create("PHAGEN")
    p.set({name: value})
    with pytest.raises(DataValidityError, match=message):
        p.ENERGY.validate("setup")


def test_single_energy_contour_reports_one_error():
    e = InputParameters.create("PHAGEN").ENERGY
    e.set(GRID=[5, 3], NE=[30, 50], SPLITSS=True)
    errors = e.validate("setup", report_invalid="ignore")
    assert len([error for error in errors if isinstance(error, DataValidityError)]) == 1
