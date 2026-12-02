from dataclasses import FrozenInstanceError, replace
from pathlib import Path

import numpy as np
import pytest

from ..input_parameters import InputParameters
from ..input_parameters_definitions import InputParametersDefinition
from ..task_definition import TaskDefinition, TaskFile
from ...outputs.readers.default import DefaultOutputReader


def _schema_for(task):
    return InputParameters.input_parameters_registry.definition_for_task(task)


@pytest.mark.parametrize("copy_values", [False, True])
def test_copy_preserves_task_binding(copy_values):
    parameters = InputParameters.create("BSFEK")

    copied = parameters.copy(copy_values=copy_values)

    assert copied.task_definition is parameters.task_definition
    assert copied.task_name == "BSFEK"
    assert copied.requested_task_name == "BSFEK"
    assert copied.definition_name == "BSF"
    assert copied.TASK.TASK() == "BSF"
    assert copied._definition is _schema_for(copied.task_definition)
    np.testing.assert_array_equal(copied.ENERGY.NE(), [200])
    assert not copied.ENERGY.NE.is_set()


@pytest.mark.parametrize("initial, target, explicit", [
    ("DOS", "SCF", None), ("SPLEED", "AIPES", None),
    ("ARPES", "AIPES", "SPLEED"), ("ARPES", "SPLEED", "ARPES"),
])
def test_change_task_retargets_schema_and_preserves_explicit_values(initial, target, explicit):
    parameters = InputParameters.create(initial)
    assert parameters.task_name == initial
    assert not parameters.TASK.TASK.is_set()
    if explicit:
        parameters.TASK.TASK = explicit
    parameters.change_task(target, retain_values=explicit is not None)
    effective = explicit or target
    assert parameters.requested_task_name == target
    assert parameters.task_name == parameters.task_definition.name == effective
    assert parameters.TASK.TASK() == effective
    assert parameters.TASK.TASK.is_set() == bool(explicit)
    assert parameters._definition is _schema_for(parameters.task_definition)
    if target == "SCF":
        assert parameters.definition_name == "SCF"
        assert parameters.task_definition.executable == "kkrscf"
        assert parameters.task_definition.mpi is True
        assert parameters.task_definition_required() is parameters.task_definition


def test_direct_schema_objects_are_detached():
    schema = InputParametersDefinition.definition_from_dict({"TEST": []})
    parameters = schema.create_object()

    assert parameters.task_definition is None
    assert parameters.task_name is None
    assert parameters.requested_task_name is None
    with pytest.raises(RuntimeError, match="not associated with an SPR-KKR task"):
        parameters.task_definition_required()
    assert parameters.copy().task_name is None
    assert parameters.copy().requested_task_name is None


@pytest.mark.parametrize("schema,error,message", [
    (InputParametersDefinition.definition_from_dict({"TEST": []}), TypeError, "must be a string"),
    ("   ", ValueError, "must not be empty"),
])
def test_task_definition_requires_schema_name(schema, error, message):
    with pytest.raises(error, match=message):
        TaskDefinition(schema)


@pytest.mark.parametrize(
    ("kwargs", "error", "message"),
    [
        ({"output_reader": DefaultOutputReader}, TypeError, "output_reader must be a string or None"),
        ({"output_reader": "SCF", "output_reader_name": "SCF"}, TypeError, "Specify only one"),
        ({"name": 1}, TypeError, "name must be a string"),
        ({"name": "   "}, ValueError, "name must not be empty"),
        ({"executable": 1}, TypeError, "executable must be a string"),
        ({"executable": "   "}, ValueError, "executable must not be empty"),
        ({"mpi": "banana"}, TypeError, "mpi must be a bool"),
        ({"mpi": 1}, TypeError, "mpi must be a bool"),
        ({"supports": "3d"}, TypeError, "supports must be an iterable"),
        ({"supports": 1}, TypeError, "supports must be an iterable"),
        ({"supports": {"0d"}}, ValueError, "Unknown system kind"),
        ({"output_reader": "   "}, ValueError, "output_reader must not be empty"),
        ({"output_reader_name": "   "}, ValueError, "output_reader must not be empty"),
    ],
)
def test_task_definition_rejects_invalid_scalar_metadata(kwargs, error, message):
    with pytest.raises(error, match=message):
        TaskDefinition("SCF", **kwargs)


def test_task_definition_is_an_immutable_value_object():
    first = TaskDefinition(
        " scf ",
        name=" scf ",
        executable=" KkrScf ",
        output_reader=" scf ",
        supports={"3d", "2d", "embedded"},
        output_files=("{dataset}.out",),
    )
    second = TaskDefinition(
        "SCF",
        name="SCF",
        executable=" KkrScf ",
        output_reader_name="SCF",
        supports={"3d", "2d", "embedded"},
        output_files=("{dataset}.out",),
    )

    assert first.input_parameters_definition_name == first.name == first.output_reader_name == "SCF"
    assert first.executable == " KkrScf "
    assert first == second
    replaced = replace(first, output_reader_name="DOS")
    assert replaced.output_reader_name == "DOS"
    assert replaced.supports == frozenset({"3d", "2d", "embedded"})
    assert replace(first) == first
    assert hash(first) == hash(second)
    with pytest.raises(FrozenInstanceError):
        first.output_reader_name = "BSF"


def test_optional_file_template_retains_metadata(tmp_path):
    task = TaskDefinition(
        "SCF",
        input_files=(TaskFile("aux.dat", optional=True),),
        output_files=(TaskFile("{dataset}_optional-*.dat", optional=True),),
    )
    parameters = InputParameters.create("SCF")
    parameters.CONTROL.DATASET = "Fe"
    registry = InputParameters.input_parameters_registry
    for kind in ("input", "output"):
        resolved = registry._resolve_file_templates(
            parameters, str(tmp_path), getattr(task, f"{kind}_files")
        )
        assert len(resolved) == 1
        assert resolved[0].optional is True
    assert task.input_files[0].optional is True


def test_optional_file_metadata_affects_task_identity():
    required = TaskDefinition("SCF", output_files=(TaskFile("x", optional=False),))
    optional = TaskDefinition("SCF", output_files=(TaskFile("x", optional=True),))
    assert required != optional
    assert hash(required) != hash(optional)
    import pickle
    restored = pickle.loads(pickle.dumps(optional))
    assert restored == optional
    assert restored.output_files[0].optional is True
    assert optional.output_files[0] != "x"
    assert required.output_files[0].pathname == "x"
    with pytest.raises(AttributeError):
        optional.output_files[0].optional = False


@pytest.mark.parametrize("kind", ("input", "output", "cache"))
def test_task_files_normalized_once_and_are_canonical_dataclass_fields(kind):
    from dataclasses import fields
    field = f"{kind}_files"
    file = TaskFile("{dataset}.dos", type="DOS", info="DOS", optional=True)
    task = TaskDefinition("SCF", **{field: (Path("input.dat"), file)})
    declarations = getattr(task, f"{kind}_files")
    assert declarations == (TaskFile("input.dat"), file)
    assert declarations[1] is file
    assert f"{kind}_files" in {f.name for f in fields(task)}
    assert not hasattr(task, f"{kind}_file_templates")

    replaced_task = replace(task, executable="custom-executable")
    assert getattr(replaced_task, field) == declarations
    hash(task)
    with pytest.raises(TypeError, match=rf"{field}\\[0\\]"):
        TaskDefinition("SCF", **{field: ([1, 2],)})
    with pytest.raises(TypeError, match="iterable of path-like strings"):
        TaskDefinition("SCF", **{field: "{dataset}.dat"})


def test_task_execution_rejects_cross_schema_selector_without_retargeting():
    parameters = InputParameters.create("SPLEED")
    parameters.TASK.TASK = "ARPES"
    assert parameters.task_name == "ARPES"
    with pytest.raises(RuntimeError, match="change_task"):
        parameters.task_definition_required()

    parameters.change_task("ARPES")
    assert parameters._definition is _schema_for(parameters.task_definition)
    assert parameters.task_definition_required().name == "ARPES"

def test_unset_required_file_template_is_not_silently_dropped(tmp_path):
    from types import SimpleNamespace

    registry = InputParameters.input_parameters_registry
    parameters = SimpleNamespace(CONTROL=SimpleNamespace(DATASET=lambda: None))
    with pytest.raises(ValueError, match="Required TaskFile template.*dataset"):
        registry._resolve_file_templates(
            parameters, str(tmp_path), (TaskFile("{dataset}.dos"),)
        )

    # Missing optional declarations and callbacks explicitly returning None
    # are not files in this configuration.
    assert registry._resolve_file_templates(
        parameters, str(tmp_path),
        (TaskFile("{dataset}.dos", optional=True), TaskFile(lambda _: None)),
    ) == ()


def test_registered_task_geometry_support_matches_native_source_audit():
    no_2d = {"CHILANDAU", "POSANI", "POSANIPREP", "POSANITAU"}
    broken = {"BONDING", "BSDOSIJ", "FSCAT", "NRAES", "NUCSSCPL",
              "PLOT2DRHO", "PLOTRHO", "T1", "TDOBS", "XES", "XRS"}
    custom = TaskDefinition("CUSTOM", executable="kkrgen")
    assert custom.supports == frozenset({"3d"})
    assert replace(custom, supports={"3d", "embedded"}).supports == frozenset({"3d", "embedded"})
    assert replace(custom, supports={"3d", "2d", "cluster"}).supports == frozenset({"3d", "2d", "cluster"})
    tasks = InputParameters.task_registry.values()
    for task in tasks:
        assert isinstance(task.supports, frozenset)
        assert ("embedded" in task.supports) == (task.name in {"SCF", "DOS", "JXC", "DMI"})
        if task.name in broken:
            assert task.supports == frozenset(), task.name
        elif task.name in no_2d:
            assert task.supports == frozenset({"3d"}), task.name
        else:
            assert {"3d", "2d"} <= task.supports, task.name
        assert "cluster" not in task.supports, task.name
