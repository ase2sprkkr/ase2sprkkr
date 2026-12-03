from dataclasses import FrozenInstanceError, replace
from pathlib import Path

import pytest

from ..input_parameters import InputParameters
from ..input_parameters_definitions import InputParametersDefinition
from ..task_definition import TaskDefinition, TaskFile
from ...outputs.readers.default import DefaultOutputReader


def _schema_for(task):
    return InputParameters.input_parameters_registry.definition_for_task(task)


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
        ({"experimental": 1}, TypeError, "experimental must be a bool"),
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
    assert first.experimental is False and replace(first, experimental=True).experimental is True
    replaced = replace(first, output_reader_name="DOS")
    assert replaced.output_reader_name == "DOS"
    assert replaced.supports == frozenset({"3d", "2d", "embedded"})
    assert replace(first) == first
    custom = TaskDefinition("CUSTOM", executable="kkrgen")
    assert custom.supports == frozenset({"3d"})
    assert replace(custom, supports={"3d", "embedded"}).supports == frozenset({"3d", "embedded"})
    assert replace(custom, supports={"3d", "2d", "cluster"}).supports == frozenset({"3d", "2d", "cluster"})
    assert hash(first) == hash(second)
    with pytest.raises(FrozenInstanceError):
        first.output_reader_name = "BSF"


@pytest.mark.parametrize("kind", ("input", "output", "cache"))
def test_task_files_normalized_once_and_are_canonical_dataclass_fields(kind, tmp_path):
    from dataclasses import fields
    field = f"{kind}_files"
    template = "{dataset}_optional-*.dat" if kind == "output" else "{dataset}.dos"
    file = TaskFile(template, type="DOS", info="DOS", optional=True)
    task = TaskDefinition("SCF", **{field: (Path("input.dat"), file)})
    declarations = getattr(task, f"{kind}_files")
    assert declarations == (TaskFile("input.dat"), file)
    assert declarations[1] is file
    parameters = InputParameters.create("SCF")
    parameters.CONTROL.DATASET = "Fe"
    resolved = parameters.input_parameters_registry._resolve_file_templates(parameters, str(tmp_path), declarations)
    assert len(resolved) == 2 and resolved[1].optional
    assert resolved[1].pathname == str(tmp_path / template.format(dataset="Fe"))
    assert resolved[1].type == file.type and resolved[1].info == file.info
    assert file != file.pathname
    assert task != replace(task, **{field: (declarations[0], replace(file, optional=False))})
    assert f"{kind}_files" in {f.name for f in fields(task)}
    assert not hasattr(task, f"{kind}_file_templates")

    replaced_task = replace(task, executable="custom-executable")
    assert getattr(replaced_task, field) == declarations
    import pickle
    assert pickle.loads(pickle.dumps(task)) == task
    hash(task)
    with pytest.raises(FrozenInstanceError):
        file.optional = False
    with pytest.raises(TypeError, match=rf"{field}\[0\]"):
        TaskDefinition("SCF", **{field: ([1, 2],)})
    with pytest.raises(TypeError, match="iterable of path-like strings"):
        TaskDefinition("SCF", **{field: "{dataset}.dat"})
    if kind == "cache":
        import os
        from kkrunner import FileSpec
        from ..task_file import as_file_spec

        declaration = TaskFile("cache", optional=True, kind="directory", write=True)
        with pytest.raises(TypeError):
            os.fspath(declaration)
        assert as_file_spec(declaration) == FileSpec("cache", optional=True, kind="directory", write=True)
        with pytest.raises(TypeError):
            as_file_spec(TaskFile(lambda parameters: "cache"))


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

