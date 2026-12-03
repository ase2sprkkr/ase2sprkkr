import io

import pytest

from ..input_parameters import InputParameters


def test_from_file_without_task_section_uses_scf_schema():
    text = """CONTROL DATASET=Fe
        ADSI=CUSTOM
        POTFIL=Fe.pot
TAU BZINT=POINTS
    NKTAB=250
ENERGY GRID={5}
    NE={32}
SCF NITER=80
    MIX=0.2
SITES NL={3}
"""
    parsed = InputParameters.from_file(io.StringIO(text))
    assert parsed.definition_name == "SCF"
    assert parsed.task_name == "SCF"
    assert parsed.CONTROL.ADSI() == "CUSTOM"
    assert parsed.SCF.NITER() == 80


def test_native_jxc_dmi_flags_roundtrip():
    from ..task_definition import TaskMismatchError

    params = InputParameters.create("DMI")
    params.CONTROL.POTFIL = "Fe.pot"
    registry = InputParameters.input_parameters_registry
    assert params.requested_task_name == params.task_name == "DMI"
    assert params.TASK.DMI() and not params.TASK.JXC()
    for expected_task in ("DMI", "JXC"):
        if expected_task == "JXC":
            params.TASK.JXC = True
        assert params.requested_task_name == "DMI"
        assert params.task_name == expected_task
        assert params.TASK.DMI() and params.TASK.JXC() == (expected_task == "JXC")
        text = params.to_string(validate=True)
        restored = InputParameters.from_file(io.StringIO(text))
        assert restored.definition_name == "JXC"
        assert restored.TASK.DMI()
        assert restored.TASK.JXC() == (expected_task == "JXC")
        assert restored.task_name == restored.TASK.TASK() == expected_task
        assert restored.task_definition is InputParameters.task_registry[expected_task]

        parsed = registry.read_for_task(InputParameters.task_registry[expected_task], io.StringIO(text))
        assert parsed.task_name == parsed.requested_task_name == expected_task
        assert parsed.task_definition is restored.task_definition
        other = "JXC" if expected_task == "DMI" else "DMI"
        with pytest.raises(TaskMismatchError):
            registry.read_for_task(InputParameters.task_registry[other], io.StringIO(text))

    # Both requested modes serialize to the same native two-flag task.
    for task in ("DMI", "JXC"):
        parsed.change_task(task)
        assert parsed.requested_task_name == parsed.task_name == task
        assert parsed.TASK.DMI() == (task == "DMI")
        assert parsed.TASK.JXC() == (task == "JXC")
    parsed.TASK.DMI = True
    assert parsed.requested_task_name == parsed.task_name == "JXC"
    assert parsed.TASK.to_string() == restored.TASK.to_string()
