import os
import subprocess
import sys
import pickle
from types import SimpleNamespace

import numpy as np
import pytest
from ...common.test.registry_helpers import package as _package

from ...common.module_registry import RegistryDefinitionError, RegistryEntryNotFound
from ..input_parameters import InputParameters
from ..task_definition import InputParametersRegistry, TaskDefinition, TaskRegistry, TaskFile


def test_ipd_task_name_can_be_constant_or_callback():
    from ..input_parameters_definitions import InputParametersDefinition
    from ..expressions import RequestedTask
    from ...common.configuration_expressions import If

    schema = InputParametersDefinition("custom", [], task_name="DOS")
    assert schema.create_object().task_name == "DOS"
    assert schema.copy().create_object().task_name == "DOS"

    dynamic = schema.copy(task_name=If(RequestedTask("SCF"), "SCF", "DOS"))
    assert dynamic.create_object().task_name == "DOS"
    assert InputParameters(dynamic, requested_task_name="SCF").task_name == "SCF"
    assert InputParameters(dynamic.copy(), requested_task_name="SCF").task_name == "SCF"

    assert schema.copy(task_name=None).create_object().task_name is None


def test_bsf_is_schema_not_task_and_views_keep_schema_defaults():
    schema = InputParameters.input_parameters_registry["BSF"]
    assert "BSF" not in InputParameters.task_registry
    assert "BSFEK" not in InputParameters.input_parameters_registry.names()
    assert {"BSFEK", "BSFKK"} <= set(InputParameters.task_registry.names())
    assert InputParameters.is_task_name("BSF") is False
    assert InputParameters.definition("BSFEK") is InputParameters.definition("BSFKK") is schema
    for view in (schema.create_object(), InputParameters.create("BSF"), InputParameters.for_definition("BSF")):
        assert view._definition is schema and view.task_name == "BSFKK" and view.name == "bsf"


def test_input_parameters_factory_entry_points():
    scf_schema = InputParameters.definition("SCF")

    from_definition = InputParameters.for_definition("SCF")
    assert from_definition._definition is scf_schema
    assert from_definition.requested_task_name is None
    assert from_definition.task_name == from_definition.definition_name == "SCF"
    assert from_definition.task_definition is InputParameters.task_registry["SCF"]

    assert InputParameters.create("SCF").requested_task_name == "SCF"

    with pytest.raises(ValueError):
        InputParameters.create("DOES_NOT_EXIST")

    # The schema and task namespaces are deliberately different.
    with pytest.raises(RegistryEntryNotFound):
        InputParameters.for_task("BSF")
    with pytest.raises(RegistryEntryNotFound):
        InputParameters.for_definition("BSFEK")

    parameters = InputParameters.create("BSFEK")
    assert parameters.requested_task_name == "BSFEK"
    assert InputParameters.create(parameters) is parameters

    filename = os.path.join(os.path.dirname(__file__), "..", "examples", "scf.in")
    assert InputParameters.create(filename).task_name == "SCF"
    with open(filename) as stream:
        assert InputParameters.create(stream).task_name == "SCF"


def test_input_parameters_registry_snapshots_result_defaults():
    # DMI exercises the shared JXC schema with a distinct requested task.
    name = "DMI"
    result = SimpleNamespace(
        last_iteration=SimpleNamespace(
            energy=SimpleNamespace(EMIN=lambda: -0.35)
        )
    )
    task = InputParameters.task_registry[name]

    parameters = InputParameters.input_parameters_registry.create_from_result(task, result)
    copied_definition = parameters._definition.copy()
    copied_parameters = copied_definition.create_object()
    copied_definition.initialize_from_result(copied_parameters, result)
    assert copied_parameters.ENERGY.EMIN() == -0.35

    assert parameters.task_name == name
    assert parameters.requested_task_name == name
    assert parameters.task_definition.name == name
    assert parameters.ENERGY.EMIN() == -0.35
    assert parameters.ENERGY.EMIN.default_value == -0.35
    assert not parameters.ENERGY.EMIN.is_set()

    parameters.ENERGY.GRID.set_default([5])
    shallow, deep = parameters.copy(copy_values=False), parameters.copy(copy_values=True)
    assert shallow.ENERGY.GRID.default_value is parameters.ENERGY.GRID.default_value
    assert deep.ENERGY.GRID.default_value is not parameters.ENERGY.GRID.default_value
    for restored in (shallow, deep, pickle.loads(pickle.dumps(parameters))):
        np.testing.assert_equal(restored.ENERGY.GRID(), parameters.ENERGY.GRID())
        assert restored.requested_task_name == name
        assert restored.task_name == name
        assert restored.TASK.DMI() == (name == "DMI")
        assert restored.TASK.JXC() == (name == "JXC")
        assert restored.ENERGY.EMIN() == restored.ENERGY.EMIN.default_value == -0.35
        assert not restored.ENERGY.EMIN.is_set()

    parameters.ENERGY.GRID.clear_default()
    parameters.ENERGY.EMIN.clear_default()
    assert parameters.ENERGY.EMIN() == -0.2
    assert not parameters.ENERGY.EMIN.is_set()
    parameters.ENERGY.EMIN.set_default(-0.35)
    parameters.ENERGY.EMIN = -0.35
    copied = parameters.copy()
    assert copied.ENERGY.EMIN() == -0.35
    assert copied.ENERGY.EMIN.is_set()

    parameters.ENERGY.EMIN = -0.5
    assert parameters.ENERGY.EMIN() == -0.5
    assert parameters.ENERGY.EMIN.is_set()


def test_explicit_task_can_reuse_schema_with_noncanonical_name():
    registry = InputParameters.input_parameters_registry
    for task in (TaskDefinition("SCF", name="SPECIAL"),
                 TaskDefinition("SCF", name="SCF", executable="different-executable")):
        assert registry.definition_for_task(task) is registry["SCF"]


def _schema_source(name, *, task=False):
    return (
        "from ase2sprkkr.input_parameters.input_parameters_definitions import InputParametersDefinition\n"
        "from ase2sprkkr.input_parameters.task_definition import TaskDefinition\n"
        "def input_parameters_definition():\n"
        f"    definition = InputParametersDefinition({name!r}, [])\n"
        + (f"    definition._task_definition = TaskDefinition({name.upper()!r})\n" if task else "")
        + "    return definition\n"
    )


def _task_source(schema, name):
    return (
        "from ase2sprkkr.input_parameters.task_definition import TaskDefinition\n"
        f"task = TaskDefinition({schema!r}, name={name!r})\n"
    )


def test_shared_schema_task_lookup_is_lazy(tmp_path, monkeypatch):
    definitions = _package(
        tmp_path, monkeypatch, "_lazy_distinct_task_ipds", {
            "shared": _schema_source("shared"),
            "broken": (
                "def input_parameters_definition():\n"
                "    raise AssertionError('Unrelated IPD was constructed')\n"
            ),
        },
    )
    tasks = _package(tmp_path, monkeypatch, "_lazy_distinct_task_entries", {
        "first": _task_source("SHARED", "FIRST"),
        "second": _task_source("SHARED", "SECOND"),
    })
    ip_registry = InputParametersRegistry(definitions)
    registry = TaskRegistry(ip_registry, tasks)
    first = registry["FIRST"]
    assert first.name == "FIRST"
    # A declared shared schema need not be constructed just to resolve a task.
    assert "SHARED" not in ip_registry._values
    assert "BROKEN" not in ip_registry._values
    assert "SECOND" not in registry.extra_tasks._values
    assert "_lazy_distinct_task_ipds.broken" not in sys.modules
    assert ip_registry.definition_for_task(first) is ip_registry["SHARED"]
    assert ip_registry.definition_for_task(registry["SECOND"]) is ip_registry["SHARED"]


def _optional_task_file(parameters):
    return f"{parameters.CONTROL.DATASET()}.optional" if parameters.CONTROL.PRINT() else None


def test_file_template_callbacks_skip_none_and_support_pickle(tmp_path):
    parameters = InputParameters.create("DOS")
    parameters.CONTROL.DATASET = "Fe"
    parameters.CONTROL.PRINT = 0
    task = TaskDefinition(
        "DOS", name="FILE_CALLBACK_TEST",
        input_files=("{dataset}.required", _optional_task_file),
        cache_files=("{dataset}.cache",),
        output_files=(TaskFile("data.dos", type="DOS", scientific=True), "log.out"),
        result_files=("other.dos",),
    )
    registry = InputParameters.input_parameters_registry
    assert tuple(map(str, registry.files_for_task(task, parameters, str(tmp_path), "input"))) == (
        str(tmp_path / "Fe.required"),
    )
    assert registry.files_for_task(task, parameters, str(tmp_path), "cache") == (
        TaskFile(str(tmp_path / "Fe.cache")),
    )
    parameters.CONTROL.PRINT = 1
    assert tuple(map(str, registry.files_for_task(task, parameters, str(tmp_path), "input"))) == (
        str(tmp_path / "Fe.required"), str(tmp_path / "Fe.optional"),
    )
    assert tuple(map(str, task.output_files)) == ("data.dos", "log.out", "other.dos")
    assert tuple(map(str, task.result_files)) == ("data.dos", "other.dos")
    assert tuple(map(str, registry.files_for_task(task, parameters, str(tmp_path), "output"))) == (
        str(tmp_path / "data.dos"), str(tmp_path / "log.out"), str(tmp_path / "other.dos"),
    )
    restored = pickle.loads(pickle.dumps(task))
    assert restored == task
    assert registry.files_for_task(restored, parameters, str(tmp_path), "input") == registry.files_for_task(
        task, parameters, str(tmp_path), "input")


def test_definitions_mapping_does_not_load_unrelated_definitions(monkeypatch):
    from ase2sprkkr.input_parameters.input_parameters import (
        _LazyInputParametersDefinitions,
    )

    class Registry:
        def __init__(self):
            self.loaded = []

        def names(self):
            return ("SCF", "BROKEN")

        def __getitem__(self, name):
            self.loaded.append(name)
            if name == "BROKEN":
                raise ImportError("broken user-provided definition")
            return "scf-schema"

    registry = Registry()
    mapping = _LazyInputParametersDefinitions(registry)
    assert list(mapping) == ["SCF", "BROKEN"]
    assert len(mapping) == 2
    assert registry.loaded == []
    assert mapping["SCF"] == "scf-schema"
    assert registry.loaded == ["SCF"]
    with pytest.raises(ImportError, match="broken user-provided"):
        mapping["BROKEN"]


@pytest.mark.parametrize("collision", (False, True))
def test_task_enumeration_ignores_invalid_entries_but_rejects_collisions(tmp_path, monkeypatch, collision):
    from ...common.module_registry import RegistryLoadWarning

    definitions = _package(tmp_path, monkeypatch, f"_enumerated_task_schemas_{collision}", {
        "good": _schema_source("good", task=True),
        **({} if collision else {"marpes": "input_parameters = object()\n",
                                 "shared": _schema_source("shared")}),
    })
    tasks = _package(tmp_path, monkeypatch, f"_enumerated_extra_tasks_{collision}", {
        **({"good": _task_source("GOOD", "GOOD")} if collision else {
            "extra": _task_source("SHARED", "EXTRA"),
            "invalid": "task = object()\n",
        }),
    })
    registry = TaskRegistry(InputParametersRegistry(definitions), tasks)
    if collision:
        with pytest.raises(RegistryDefinitionError, match="defined both"):
            registry.names()
        with pytest.raises(RegistryDefinitionError, match="defined both"):
            registry["GOOD"]
    else:
        with pytest.warns(RegistryLoadWarning) as record:
            assert set(registry.names()) == {"GOOD", "EXTRA"}
        assert len(record) == 2
        with pytest.warns(RegistryLoadWarning, match="Skipping invalid registry entry MARPES"):
            assert {task.name for task in registry.values()} == {"GOOD", "EXTRA"}
        assert {registry[name].name for name in ("GOOD", "EXTRA")} == {"GOOD", "EXTRA"}
        with pytest.raises(RegistryDefinitionError, match="required export"):
            registry.input_parameters_registry["MARPES"]
        with pytest.raises(RegistryDefinitionError, match="must be TaskDefinition"):
            registry.extra_tasks["INVALID"]


def test_cli_and_input_autodetection_with_broken_user_schema(tmp_path):
    config_dir = tmp_path / "ase2sprkkr"
    custom = config_dir / "input_parameters"
    custom.mkdir(parents=True)
    (custom / "marpes.py").write_text("input_parameters = object()\n")
    work = tmp_path / "work"
    work.mkdir()
    env = os.environ.copy()
    env["XDG_CONFIG_HOME"] = str(tmp_path)
    env.pop("ASE2SPRKKR_NO_USER_PROFILE", None)

    examples = os.path.join(os.path.dirname(__file__), "..", "examples", "scf.in")

    commands = (
        ([sys.executable, "-m", "ase2sprkkr_cli", "info", "--task=scf"], False),
        ([sys.executable, "-c", (
            "from ase2sprkkr.input_parameters.input_parameters import InputParameters; "
            "assert 'SCF' in InputParameters.task_registry.names(); "
            "assert InputParameters.from_file(" + repr(examples) + ").task_name == 'SCF'"
        )], True),
    )
    for command, should_warn in commands:
        completed = subprocess.run(
            command, cwd=work, env=env, capture_output=True, text=True,
            timeout=45, check=False,
        )
        assert completed.returncode == 0, (
            f"{command!r} failed: {completed.stderr}\n{completed.stdout}"
        )
        assert ("Skipping invalid registry entry" in completed.stderr) == should_warn


def test_change_task_preserves_requested_schema(monkeypatch):
    from ..input_parameters import TaskSchemaError

    registry = InputParameters.input_parameters_registry
    original = registry.definition_for_task
    target = InputParameters.definition("SCF").copy(task_name="DOS")
    parameters = InputParameters.create("DOS")
    parameters.CONTROL.DATASET = "Fe"
    monkeypatch.setattr(registry, "definition_for_task",
                        lambda task: target if task.name == "SCF" else original(task))
    parameters.change_task("SCF", retain_values=True)
    assert parameters._definition is target
    assert parameters.CONTROL.DATASET() == "Fe"
    with pytest.raises(TaskSchemaError):
        parameters.task_definition_required()
