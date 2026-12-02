import pytest

from ..input_parameters import InputParameters
from ..input_parameters_definitions import InputParametersDefinition
from ..task_definition import TaskDefinition
from ...common.module_registry import RegistryEntryNotFound
from ...outputs.reader_registry import reader_registry
from ...outputs.readers.default import DefaultOutputReader
from ...outputs.task_result import KkrOutputReader
from ...sprkkr.executables import executables


def test_builtin_tasks_resolve_readers_and_cover_specialized_readers():
    expected = {
        "SCF": "SCF", "DOS": "DOS", "JXC": "JXC", "BSFEK": "BSF", "BSFKK": "BSF",
        "ARPES": "ARPES", "AIPES": "SPEC", "BAND": "SPEC", "SPLEED": "SPLEED",
        "PHAGEN": "DEFAULT", "TORQUE": "DEFAULT", "XAS": "XAS", "GILBERT": "DEFAULT",
    }
    assert reader_registry["DEFAULT"] is DefaultOutputReader
    claimed_readers = set()
    # Enumerating this lazy registry loads every task definition. Check both
    # sides of the reader mapping in the same traversal.
    for task in InputParameters.task_registry.values():
        assert task.executable in executables
        reader = reader_registry.class_for_task(task)
        assert issubclass(reader, KkrOutputReader)
        if task.name in expected:
            assert reader is reader_registry[expected[task.name]]
            assert reader_registry.class_for_task_name(task.name) is reader
        claimed_readers.add(
            task.output_reader_name
            if task.output_reader_name is not None
            else executables[task.executable].default_output_reader
        )

    specialized_readers = set(reader_registry.names(include_aliases=False)) - {
        "DEFAULT"
    }
    assert specialized_readers <= claimed_readers


def test_custom_executable_reader_requires_valid_explicit_mapping():
    from dataclasses import replace
    task = TaskDefinition("SCF", name="CUSTOM", executable="my-custom-sprkkr")
    with pytest.raises(RegistryEntryNotFound, match="my-custom-sprkkr"):
        reader_registry.class_for_task(task)
    with pytest.raises(RegistryEntryNotFound):
        reader_registry.class_for_task(replace(task, output_reader_name="NO-SUCH-READER"))
    assert reader_registry.class_for_task(replace(task, output_reader_name="SCF")) is reader_registry["SCF"]


@pytest.mark.parametrize("parameters_kind", ("matching", "detached", "missing"))
def test_task_output_reader_accepts_matching_detached_or_missing_parameters(
    tmp_path, parameters_kind,
):
    task = InputParameters.task_registry["SCF"]
    if parameters_kind == "matching":
        parameters = InputParameters.create("SCF")
        assert parameters.task_definition_required() is task
        reader = parameters.output_reader(directory=tmp_path, print_info=True)
        assert reader.directory == tmp_path
        assert type(reader) is type(task.output_reader(parameters))
        from types import SimpleNamespace
        assert task.output_reader(parameters, calculator=SimpleNamespace(directory=tmp_path), directory="").directory == ""
        with pytest.raises(TypeError, match="directory must be a path-like object or None"):
            task.output_reader(parameters, directory=False)
    elif parameters_kind == "detached":
        schema = InputParametersDefinition.definition_from_dict({"TEST": []})
        parameters = schema.create_object()
        assert parameters.task_definition is None
        reader = task.output_reader(parameters)
    else:
        parameters = None
        reader = task.output_reader()

    assert type(reader) is reader_registry["SCF"]
    assert reader.input_parameters is parameters
    assert reader.task_name == "SCF"


def test_task_output_reader_rejects_parameters_for_another_task():
    scf = InputParameters.task_registry["SCF"]
    parameters = InputParameters.create("DOS")

    with pytest.raises(ValueError, match="represent task 'DOS'.*'SCF'"):
        scf.output_reader(parameters)
