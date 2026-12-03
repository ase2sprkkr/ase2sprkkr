"""Shared energy defaults must keep task values, precedence, and copy semantics."""
from io import StringIO
import pickle

import pytest

from ase2sprkkr.input_parameters.input_parameters import InputParameters
from ase2sprkkr.input_parameters.definitions._sections import ENERGY, TASK
from ase2sprkkr.input_parameters.input_parameters_definitions import InputParametersDefinition
from ase2sprkkr.common.warnings import DataValidityError
from ase2sprkkr.common.dangerous_values import DangerousValue


@pytest.mark.parametrize("native, defaults", [(False, (-6., 4.)), (True, (-8., 5.))])
def test_energy_reference_precedence(native, defaults):
    if native:
        p = InputParameters.create("arpes")
        p.CONTROL.POTFIL = "Fe.pot"
        p.validate("save")
    else:
        definition = InputParametersDefinition('energy-test', [
            TASK('DOS'), ENERGY(emin=(.1, 'Minimum', -6.), emax=(.7, 'Maximum', 4.))])
        p = definition.create_object()
        copied = definition.copy().create_object()
        assert (copied.ENERGY.EMINEV(), copied.ENERGY.EMAXEV()) == defaults

    assert (p.ENERGY.EMINEV(), p.ENERGY.EMAXEV()) == defaults
    assert p.ENERGY.EMIN() is None
    if native:
        assert p.ENERGY.EMAX() is None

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


@pytest.mark.parametrize("name", ["EMIN", "EMAX"])
def test_mixed_reference_is_editable_but_not_saveable(name):
    p = InputParameters.create("arpes")
    p.CONTROL.POTFIL = "Fe.pot"
    p.ENERGY[name].set(.2)
    with pytest.raises(DataValidityError, match="must be supplied together"):
        p.validate("save")


@pytest.mark.parametrize('task,emin,emax', [('scf', -.2, None), ('dos', -.2, 1.),
                                        ('bsfek', -.2, -1.), ('bsfkk', .7, .7)])
def test_absolute_task_defaults_are_preserved(task, emin, emax):
    p = InputParameters.create(task)
    assert p.ENERGY.EMIN() == emin
    if task == "bsfek":
        assert p.ENERGY.GRID().tolist() == ["3"]
    if emax is not None:
        assert p.ENERGY.EMAX() == emax
    p.ENERGY.EMINEV = -2.
    assert p.ENERGY.EMIN() is None
    p.ENERGY.EMINEV.clear()
    assert p.ENERGY.EMIN() == emin


@pytest.mark.parametrize('task,theta,phi,spol', [('ARPES', 0., 0., 2), ('SPLEED', 45., 270., 1)])
def test_spectroscopy_defaults_follow_reader(task, theta, phi, spol):
    p = InputParameters.create('arpes')
    p.TASK.TASK = task
    assert tuple(p.SPEC_EL.THETA()) == (theta, theta)
    assert tuple(p.SPEC_EL.PHI()) == (phi, phi)
    assert p.SPEC_EL.NT() == p.SPEC_EL.NP() == 1
    assert p.SPEC_EL.SPOL() == spol


@pytest.mark.parametrize("task", ("DOS", "XAS"))
def test_absolute_energy_bounds_are_optional_in_parsed_input(task):
    p = InputParameters.create(task)
    p.CONTROL.POTFIL = "Fe.pot"
    original = p.to_string()
    lines = original.splitlines()
    missing_bounds = "\n".join(
        line for line in lines if not line.strip().startswith(("EMIN=", "EMAX="))
    ) + "\n"
    assert missing_bounds != original
    restored = p._definition.read_from_string(missing_bounds)

    # Omitting a keyword must not change the Python task defaults or their
    # serialization policy; SPRKKR's native omitted-value behavior is separate.
    for name in ("EMIN", "EMAX"):
        assert restored.ENERGY[name]() == p.ENERGY[name]()
    assert restored.to_string() == original


def test_derived_upper_bound_is_optional_too():
    p = InputParameters.create("WFPLOT")
    p.CONTROL.POTFIL = "Fe.pot"
    without_upper = "\n".join(
        line for line in p.to_string().splitlines()
        if not line.strip().startswith("EMAX=")
    ) + "\n"
    restored = p._definition.read_from_string(without_upper)
    assert restored.ENERGY["EMAX"]() == restored.ENERGY.EMIN()


def test_optional_absolute_bounds_do_not_disable_relative_pair_validation():
    p = InputParameters.create("DOS")
    p.ENERGY.EMINEV = -3.0
    with pytest.raises(DataValidityError, match="must be supplied together") as error:
        p.validate("setup")
    assert error.value.path == ("ENERGY", "EMIN")
    p.ENERGY.EMINEV.clear()
    p.ENERGY.SPLITSS = True
    assert {error.path for error in p.validate("setup", report_invalid="ignore")
            if isinstance(error, DataValidityError)} == {("ENERGY", "GRID", 1), ("ENERGY", "NE", 1)}
    p.ENERGY.NE.set([32, 32])
    p.ENERGY.GRID.set(DangerousValue(3, validate=False))
    p.ENERGY.validate("setup")
    p.ENERGY.GRID.set([3, 3])
    p.validate("setup")
