import pytest

from ..input_parameters import InputParameters
from ..input_parameters_definitions import InputParametersDefinition
from ..task_definition import TaskDefinition
from ...common.module_registry import RegistryEntryNotFound
from ...outputs.reader_registry import reader_registry
from ...outputs.readers.default import DefaultOutputReader
from ...outputs.task_result import KkrOutputReader
from ...sprkkr.executables import executables


LEGACY_TASKS = {
    "ARPES", "BSFEK", "BSFKK", "DOS", "GILBERT",
    "JXC", "PHAGEN", "SCF", "TORQUE", "XAS",
}


def test_builtin_task_metadata_and_reader_coverage():
    no_2d = {"CHILANDAU", "POSANI", "POSANIPREP", "POSANITAU"}
    broken = {"BONDING", "BSDOSIJ", "FSCAT", "NRAES", "NUCSSCPL",
              "PLOT2DRHO", "PLOTRHO", "T1", "TDOBS", "XES", "XRS"}
    expected = {
        "SCF": "SCF", "DOS": "DOS", "JXC": "JXC", "BSFEK": "BSF", "BSFKK": "BSF",
        "ARPES": "ARPES", "AIPES": "SPEC", "BAND": "SPEC", "SPLEED": "SPLEED",
        "PHAGEN": "DEFAULT", "TORQUE": "DEFAULT", "XAS": "XAS", "GILBERT": "DEFAULT",
    }
    assert reader_registry["DEFAULT"] is DefaultOutputReader
    claimed_readers = set()
    stable, experimental = set(), set()
    # Enumerating this lazy registry loads every task definition. Check both
    # sides of the reader mapping in the same traversal.
    for task in InputParameters.task_registry.values():
        assert task.executable in executables
        if task.name in {"AES", "SCF", "PLOTSFN"}:
            schema = InputParameters.input_parameters_registry[task.name]
            assert schema.experimental is (task.name != "SCF")
            if task.name == "AES":
                assert schema._task_definition is task
        (experimental if task.experimental else stable).add(task.name)
        assert isinstance(task.supports, frozenset)
        assert ("embedded" in task.supports) == (task.name in {"SCF", "DOS", "JXC", "DMI"})
        if task.name in broken:
            assert task.supports == frozenset(), task.name
        elif task.name in no_2d:
            assert task.supports == frozenset({"3d"}), task.name
        else:
            assert {"3d", "2d"} <= task.supports, task.name
        assert "cluster" not in task.supports, task.name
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
    assert stable == LEGACY_TASKS
    assert {"DMI", "AES", "PLOTSFN"} <= experimental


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
        parameters.change_task("DOS")
        with pytest.raises(ValueError, match="represent task 'DOS'.*'SCF'"):
            task.output_reader(parameters)
        parameters.change_task("SCF")
    elif parameters_kind == "detached":
        schema = InputParametersDefinition.definition_from_dict({"TEST": []})
        parameters = schema.create_object()
        assert parameters.task_definition is parameters.task_name is parameters.requested_task_name is None
        with pytest.raises(RuntimeError, match="not associated with an SPR-KKR task"):
            parameters.task_definition_required()
        copied = parameters.copy()
        assert copied.task_name is copied.requested_task_name is None
        reader = task.output_reader(parameters)
    else:
        parameters = None
        reader = task.output_reader()

    assert type(reader) is reader_registry["SCF"]
    assert reader.input_parameters is parameters
    assert reader.task_name == "SCF"
