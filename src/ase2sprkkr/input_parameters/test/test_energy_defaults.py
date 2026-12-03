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
    else:
        assert restored.to_string() == original
    if task == "DOS":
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
