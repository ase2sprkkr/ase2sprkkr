from io import StringIO
from pathlib import Path
import re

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


def test_read_for_task_uses_definition_reader_without_expected_task_context(monkeypatch):
    registry = InputParameters.input_parameters_registry
    task = InputParameters.task_registry["BSFEK"]
    definition = registry["BSF"]
    parameters = InputParameters.create("BSFEK")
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
            {"inputfile": "historical.inp", "allow_incomplete": False},
        )
    ]
    assert out.requested_task_name == "BSFEK"


def test_read_for_task_accepts_explicit_unregistered_schema(monkeypatch):
    registry = InputParameters.input_parameters_registry
    task = InputParameters.task_registry["SCF"]
    definition = InputParametersDefinition("experimental", [])
    parameters = InputParameters.create("SCF")

    monkeypatch.setattr(
        definition,
        "read_from_file",
        lambda _file, **_kwargs: parameters,
    )

    assert (
        registry.read_for_task(
            task,
            "experimental.inp",
            input_definition=definition,
        )
        is parameters
    )


@pytest.mark.parametrize("correct,wrong,filename", [
    ("ARPES", "SPLEED", "arpes.in"), ("BSFEK", "BSFKK", "bsf.inp"),
])
@pytest.mark.filterwarnings("ignore:^Set finite positive incident EMINEV:ase2sprkkr.common.warnings.DataValidityError")
@pytest.mark.filterwarnings("ignore:^This SPLEED definition uses fixed finite incidence angles:ase2sprkkr.common.warnings.DataValidityError")
@pytest.mark.filterwarnings("ignore:^Fixed-angle SPLEED requires NT=NP=1:ase2sprkkr.common.warnings.DataValidityError")
@pytest.mark.filterwarnings("ignore:^This dedicated definition requires TASK SPLEED:ase2sprkkr.common.warnings.DataValidityError")
def test_read_for_task_checks_native_identity(correct, wrong, filename):
    registry = InputParameters.input_parameters_registry
    tasks = InputParameters.task_registry
    parsed = registry.read_for_task(tasks[correct], EXAMPLES / filename)
    assert parsed.task_name == parsed.task_definition.name == parsed.requested_task_name == correct
    with pytest.raises(TaskMismatchError, match=rf"read for task '{wrong}'.*task '{correct}'"):
        registry.read_for_task(tasks[wrong], EXAMPLES / filename)


def test_expected_task_does_not_supply_missing_bsf_mode():
    text = (EXAMPLES / "bsf.inp").read_text().replace("\tNE={200}\n", "", 1)
    registry = InputParameters.input_parameters_registry
    task = InputParameters.task_registry["BSFEK"]

    with pytest.raises((pp.ParseBaseException, DataValidityError, TaskMismatchError)):
        registry.read_for_task(task, StringIO(text))


@pytest.mark.parametrize("requested", ("ARPES", "AIPES", "SPLEED", "BAND"))
def test_shared_task_default_is_materialized_when_writing(requested):
    parameters = InputParameters.create(requested)
    parameters.CONTROL.POTFIL = "case.pot"

    text = parameters.to_string(validate=True)

    assert re.search(rf"(?m)^TASK\s+{requested}\s*$", text)

    task = InputParameters.task_registry[requested]
    parsed = InputParameters.input_parameters_registry.read_for_task(
        task, StringIO(text)
    )
    assert parsed.task_name == requested
    missing_selector = re.sub(rf"(?m)^(TASK\s+){requested}\b", r"\1", text, count=1)
    assert missing_selector != text
    with pytest.raises(pp.ParseBaseException):
        InputParameters.definition(requested).read_from_string(missing_selector)
    with pytest.raises(pp.ParseBaseException):
        InputParameters.input_parameters_registry.read_for_task(task, StringIO(missing_selector))
    if requested == "SPLEED":
        with pytest.raises(TaskMismatchError):
            InputParameters.input_parameters_registry.read_for_task(InputParameters.task_registry["ARPES"], StringIO(text))
