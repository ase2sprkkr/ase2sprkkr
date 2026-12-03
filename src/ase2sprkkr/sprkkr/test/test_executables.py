from dataclasses import FrozenInstanceError

import pytest

from ase2sprkkr.sprkkr.executables import executables as public_executables
from ...common.module_registry import RegistryDefinitionError
from ..executables import ExecutableDefinition, _ExecutableRegistry, executables, resolve_task_executable


def test_executable_definition_normalizes_reader_name_only():
    definition = ExecutableDefinition(" CustomExecutable ", default_output_reader=" spec ",
                                      description="Custom executable")
    assert definition.name == " CustomExecutable "
    assert definition.default_output_reader == "SPEC"
    assert definition.description == "Custom executable"


@pytest.mark.parametrize(
    ("kwargs", "error"),
    (
        ({"name": None}, TypeError),
        ({"name": "   "}, ValueError),
        ({"name": "custom", "default_output_reader": None}, TypeError),
        ({"name": "custom", "default_output_reader": "   "}, ValueError),
        ({"name": "custom", "description": None}, TypeError),
        ({"name": "custom", "cluster_variant": False}, TypeError),
        ({"name": "custom", "cluster_variant": " "}, ValueError),
    ),
)
def test_executable_definition_rejects_invalid_metadata(kwargs, error):
    with pytest.raises(error):
        ExecutableDefinition(**kwargs)


@pytest.mark.parametrize("items,error,message", [
    (("custom",), TypeError, "ExecutableDefinition"),
    ((ExecutableDefinition("custom"), ExecutableDefinition("custom")), RegistryDefinitionError, "Duplicate executable"),
])
def test_executable_registry_rejects_invalid_definitions(items, error, message):
    with pytest.raises(error, match=message):
        _ExecutableRegistry(items)


def test_executables_is_public_read_only_metadata():
    assert {name: executables[name].default_output_reader for name in
            ("kkrscf", "kkrgen", "kkrspec", "kkrchi")} == {
        "kkrscf": "DEFAULT", "kkrgen": "DEFAULT", "kkrspec": "SPEC", "kkrchi": "DEFAULT",
    }
    assert public_executables is executables
    assert not hasattr(public_executables, "register")

    with pytest.raises(TypeError):
        public_executables["custom"] = ExecutableDefinition("custom")

    with pytest.raises(FrozenInstanceError):
        public_executables["kkrscf"].description = "Changed"


def test_resolve_native_executable_from_input_parameters():
    from ase2sprkkr import InputParameters

    parameters = InputParameters.create("SCF")
    names = (("kkrscf", "embscf"), ("kkrgen", "embgen"),
             ("kkrspec", None), ("my-custom-binary", None))
    for name, _ in names:
        assert executables.resolve(name, parameters) == name
    parameters.CONTROL.CLUTYPE = "embedded"
    for name, cluster_name in names:
        if cluster_name is None:
            with pytest.raises(ValueError, match="does not support embedded"):
                executables.resolve(name, parameters)
        else:
            assert executables[name].resolve(parameters) == cluster_name
    parameters.CONTROL.CLUTYPE = "other"
    with pytest.raises(ValueError, match="Unsupported SPR-KKR CLUTYPE"):
        executables["kkrscf"].resolve(parameters)

    from ase2sprkkr.input_parameters.input_parameters_definitions import InputParametersDefinition, InputSectionDefinition

    custom = InputParametersDefinition("custom", [InputSectionDefinition("CONTROL", [])]).create_object()
    assert executables["kkrscf"].resolve(custom) == "kkrscf"


@pytest.mark.parametrize(("task", "native_name"), [
    ("SCF", "embscf"), ("DOS", "embgen"), ("JXC", "embgen"), ("DMI", "embgen"),
    *((task, None) for task in (
        "PHAGEN", "XAS", "GILBERT", "ARPES", "TORQUE", "APS", "COMPTON",
        "POSANI", "POSANIPREP", "POSANITAU", "STONER", "VBPES",
    )),
])
def test_only_explicitly_enabled_tasks_resolve_embedded_executable(task, native_name):
    from ase2sprkkr import InputParameters

    parameters = InputParameters.create(task)
    definition = parameters.task_definition
    assert resolve_task_executable(definition, parameters) == definition.executable
    parameters.CONTROL.CLUTYPE = "embedded"
    assert ("embedded" in definition.supports) == (native_name is not None)
    if native_name is None:
        with pytest.raises(ValueError, match="not enabled for embedded-cluster"):
            resolve_task_executable(definition, parameters)
    else:
        from types import SimpleNamespace
        from ..profile import SPRKKRProfile

        executable = resolve_task_executable(definition, parameters)
        assert executable == native_name
        spec = SPRKKRProfile(executable_dir="/opt/sprkkr", mpi=2).create_execution(
            executable, SimpleNamespace(name="/tmp/cluster.inp"), "/tmp/Fe.out", "/tmp",
            mpi_supported=True,
        )
        assert spec.argv == (f"/opt/sprkkr/{native_name}",)
        assert spec.mpi_argv == (f"/opt/sprkkr/{native_name}MPI", "cluster.inp")


@pytest.mark.parametrize("source", ["potential", "path", "input"])
def test_create_run_rejects_unsupported_2d_before_opening_files(source, tmp_path):
    from pathlib import Path
    from ase2sprkkr import InputParameters, Potential, SPRKKR

    source_path = Path(__file__).parents[2] / "potentials" / "examples" / "GeTe.pot"
    parameters = InputParameters.for_task("CHILANDAU")
    if source == "potential":
        potential = Potential.from_file(source_path)
    elif source == "path":
        potential = source_path
    else:
        parameters.CONTROL.POTFIL = str(source_path)
        potential = False

    existing_input = tmp_path / "run.inp"
    existing_input.write_text("keep this file\n", encoding="utf-8")
    with pytest.raises(ValueError, match="CHILANDAU.*does not support 2D"):
        SPRKKR().create_run(
            potential=potential, input_parameters=parameters, directory=tmp_path,
            input_file="run.inp", output_file="run.out", empty_spheres=False,
        )
    assert existing_input.read_text(encoding="utf-8") == "keep this file\n"
    assert not (tmp_path / "run.out").exists()


def test_file_only_potential_uses_explicit_atoms_for_task_validation(tmp_path):
    from ase import Atoms
    from ase2sprkkr import InputParameters, SPRKKR

    params = InputParameters.for_task("DOS")
    path = tmp_path / "native.pot"
    path.write_text("native file is intentionally not parsed")
    params.CONTROL.POTFIL = str(path)

    with pytest.raises(ValueError, match="free clusters"):
        SPRKKR().prepare(
            atoms=Atoms("Fe", cell=[2, 2, 2], pbc=False),
            potential=False, input_parameters=params,
            input_file="dos.inp", directory=tmp_path, empty_spheres=False,
        )
    assert not (tmp_path / "dos.inp").exists()
