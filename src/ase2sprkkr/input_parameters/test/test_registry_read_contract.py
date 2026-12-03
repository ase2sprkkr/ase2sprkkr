from io import StringIO
from pathlib import Path

import pyparsing as pp
import pytest

from ...common.warnings import DataValidityError
from ..input_parameters import InputParameters
from ..input_parameters_definitions import InputParametersDefinition
from ..task_definition import TaskMismatchError, TaskRegistry


EXAMPLES = Path(__file__).parent.parent / "examples"


def test_task_name_is_schema_derived_without_task_registry_lookup(monkeypatch):
    scf = InputParameters.create("SCF")
    bsf = InputParameters.create("BSFEK")

    def must_not_resolve(_self, _name):
        raise AssertionError("task_name must not resolve TaskDefinition")

    monkeypatch.setattr(TaskRegistry, "__getitem__", must_not_resolve)

    assert scf._definition.task_definition_name(scf) == "SCF"
    assert scf.task_name == "SCF"
    assert bsf.task_name == "BSFEK"


@pytest.mark.parametrize("name,unregistered", [("BSFEK", False), ("SCF", True)])
def test_read_for_task_uses_explicit_definition_without_expected_task_context(monkeypatch, name, unregistered):
    registry = InputParameters.input_parameters_registry
    task = InputParameters.task_registry[name]
    definition = InputParametersDefinition("experimental", []) if unregistered else registry["BSF"]
    parameters = InputParameters.create(name)
    if name == "BSFEK":
        parameters.ENERGY.NE = [200]
    parameters._requested_task_name = None
    calls = []

    def read_from_file(file, *, allow_dangerous=False, **kwargs):
        calls.append((file, allow_dangerous, kwargs))
        return parameters

    monkeypatch.setattr(definition, "read_from_file", read_from_file)

    out = registry.read_for_task(
        task,
        "historical.inp",
        input_definition=definition,
        allow_dangerous=True,
    )

    assert out is parameters
    assert calls == [
        (
            "historical.inp",
            True,
            {"allow_incomplete": False},
        )
    ]
    assert out.requested_task_name == name


def test_expected_task_does_not_supply_missing_bsf_mode():
    text = (EXAMPLES / "bsf.inp").read_text()
    registry = InputParameters.input_parameters_registry
    tasks = InputParameters.task_registry
    with pytest.raises(TaskMismatchError, match="read for task 'BSFKK'.*task 'BSFEK'"):
        registry.read_for_task(tasks["BSFKK"], StringIO(text))
    with pytest.raises((pp.ParseBaseException, DataValidityError, TaskMismatchError)):
        registry.read_for_task(tasks["BSFEK"], StringIO(text.replace("\tNE={200}\n", "", 1)))
