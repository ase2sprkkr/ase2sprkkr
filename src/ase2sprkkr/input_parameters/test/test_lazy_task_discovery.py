"""Task enumeration reads class metadata without constructing native IPDs."""

import os
from pathlib import Path
import subprocess
import sys
import textwrap

import pytest


def _cold_run(config_root, code):
    env = os.environ.copy()
    env["XDG_CONFIG_HOME"] = str(config_root)
    result = subprocess.run(
        [sys.executable, "-c", textwrap.dedent(code)],
        env=env, capture_output=True, text=True, timeout=90,
    )
    assert result.returncode == 0, result.stdout + "\n" + result.stderr


@pytest.mark.smoke
def test_task_names_are_cached_without_materializing_ipds(tmp_path):
    _cold_run(tmp_path / "isolated-config", """
        from ase2sprkkr.input_parameters.input_parameters import InputParameters

        from ase2sprkkr.input_parameters.input_parameters_definitions import (
            _task_selector_map, _builtin_ipd_names, _BUILTIN_TASK_SELECTOR_ALIASES, _normalized_task_selectors,
        )
        schemas = InputParameters.input_parameters_registry
        tasks = InputParameters.task_registry
        assert not schemas._values
        assert not tasks.extra_tasks._values

        names = tasks.names()
        assert tasks.names() is names
        assert len(names) == len(set(names))
        assert names == tuple(sorted(names))
        assert {"SCF", "DOS", "XAS", "BSFEK", "BSFKK", "JXC", "DMI"} <= set(names)
        assert "BSF" not in names
        assert "ARPES" in names  # Declared separately in tasks/arpes.py.
        assert schemas._values == {}, sorted(schemas._values)

        assert tasks["DOS"] is schemas.definition_class("DOS")._task_definition
        assert tasks["SCF"] is schemas.definition_class("SCF")._task_definition
        assert tasks["BSFEK"].input_parameters_definition_name == "BSF"
        assert tasks["BSFKK"].input_parameters_definition_name == "BSF"
        assert tasks["DMI"].input_parameters_definition_name == "JXC"
        assert schemas._values == {}, sorted(schemas._values)

        filtered = tasks.names(name_contains="DO")
        assert filtered == tuple(name for name in names if "DO" in name)
        assert {"BSDOSIJ", "DOS", "TDOBS"} <= set(filtered)
        assert tasks.names(name_contains="DO") is filtered
        assert schemas._values == {}
        assert tasks.names.cache_info().hits >= 1
        all_names = names
        for name in ("BSFEK", "BSFKK", "DMI", "JXC"):
            assert tasks[name].input_parameters_definition_name in schemas
        declared = set()
        aliases = _BUILTIN_TASK_SELECTOR_ALIASES
        assert aliases == {'DMI': 'JXC'}
        builtins = set(_builtin_ipd_names())
        for name in schemas.names(include_aliases=False):
            cls = schemas.definition_class(name)
            assert cls is not None, name
            assert callable(cls.create_definition), name
            if name in builtins:
                expected = {name, *(alias for alias, target in aliases.items() if target == name)}
                assert set(_normalized_task_selectors(cls.task_selectors, name)) == expected
            task = getattr(cls, "_task_definition", None)
            if task is None:
                continue
            assert task.name == name, (name, task.name)
            assert tasks[name] is task
            assert name in all_names
            declared.add(name)
        assert declared
        assert not schemas._values
        selectors = _task_selector_map()
        assert not schemas._values
        assert 'DOS' in selectors
        assert 'DMI' in selectors and 'JXC' in selectors
        assert selectors['DMI'] == selectors['JXC']
        assert set(schemas._values) == {'JXC'}

        # AIPES and the PLOT helper create a copy/base-class instance rather
        # than an instance of the exported definition class.
        for name in ("DOS", "SCF", "AIPES", "BAND", "SPLEED",
                     "PLOTPOT", "PLOT2DPOT", "PLOT2DRHO", "GILBERT"):
            expected = tasks[name]
            schema = schemas[name]
            assert schema._task_definition is expected, name
            assert schemas[name] is schema
        assert "BSF" not in tasks.names()
        assert schemas["BSF"]._task_definition is None
        assert schemas["JXC"]._task_definition is None
    """)


@pytest.mark.smoke
def test_custom_task_is_declared_on_class_without_building_schema(tmp_path):
    config_root = tmp_path / "xdg"
    directory = config_root / "ase2sprkkr" / "input_parameters"
    directory.mkdir(parents=True)
    (directory / "custom.py").write_text(textwrap.dedent("""
        from ase2sprkkr.input_parameters.task_definition import TaskDefinition
        from ase2sprkkr.input_parameters.input_parameters_definitions import (
            InputParametersDefinition,
        )

        class UserDefinition(InputParametersDefinition):
            _task_definition = TaskDefinition("CUSTOM", executable="kkrgen")

            @classmethod
            def create_definition(cls):
                raise AssertionError("Listing tasks must not construct this IPD")

        definition = UserDefinition
    """))

    _cold_run(config_root, """
        from ase2sprkkr.input_parameters.input_parameters import InputParameters

        schemas = InputParameters.input_parameters_registry
        tasks = InputParameters.task_registry
        assert "CUSTOM" in tasks.names()
        assert tasks["CUSTOM"] is schemas.definition_class("CUSTOM")._task_definition
        assert schemas._values == {}
    """)


@pytest.mark.smoke
def test_dos_autodetection_avoids_all_other_definition_modules(tmp_path):
    path = Path(__file__).resolve().parent.parent / "examples" / "dos.in"
    _cold_run(tmp_path, f"""
from ase2sprkkr.input_parameters.input_parameters import InputParameters
from ase2sprkkr.input_parameters.input_parameters_definitions import (
    InputParametersDefinition, _task_selector_map,
)

reg = InputParameters.input_parameters_registry
assert not reg._values
cls = reg.definition_class('DOS')
original = cls.create_definition.__func__
calls = []
def counted(definition_type):
    calls.append(definition_type)
    return original(definition_type)
cls.create_definition = classmethod(counted)

parameters = InputParametersDefinition.from_file({str(path)!r})
assert reg['DOS'] is reg['DOS'] is parameters._definition
assert calls == [cls], calls
assert parameters.definition_name == 'DOS'
assert _task_selector_map.cache_info().currsize == 1
assert set(reg._values) == {{'DOS'}}
assert 'JXC' not in reg._modules
assert 'ARPES' not in reg._modules
""")

