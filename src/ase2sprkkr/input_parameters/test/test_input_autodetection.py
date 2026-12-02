import io

import pytest

from ..input_parameters import InputParameters


def _roundtrip(parameters):
    stream = io.StringIO(parameters.to_string(validate=True))
    return InputParameters.from_file(stream)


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


@pytest.mark.parametrize(
    ("requested", "include_secondary_jxc", "expected_task"),
    (
        pytest.param("DMI", False, "DMI", id="dmi-only"),
        pytest.param("DMI", True, "JXC", id="dmi-with-jxc"),
        pytest.param("JXC", False, "JXC", id="jxc-with-dmi"),
    ),
)
def test_native_jxc_dmi_flags_roundtrip(
    requested, include_secondary_jxc, expected_task,
):
    params = InputParameters.create(requested)
    params.CONTROL.POTFIL = "Fe.pot"
    assert params.requested_task_name == params.task_name == requested
    assert params.TASK.JXC() == (requested == "JXC")
    assert params.TASK.DMI() == (requested == "DMI")
    if requested == "JXC":
        params.TASK.DMI = True
    elif include_secondary_jxc:
        params.TASK.JXC = True

    assert params.requested_task_name == requested
    assert params.task_name == expected_task
    assert params.TASK.DMI() and params.TASK.JXC() == (expected_task == "JXC")
    restored = _roundtrip(params)

    assert restored.definition_name == "JXC"
    assert restored.TASK.DMI()
    assert restored.TASK.JXC() == (expected_task == "JXC")
    assert restored.task_name == expected_task
    assert restored.task_definition is InputParameters.task_registry[expected_task]
    assert restored.TASK.TASK() == expected_task


def test_changing_between_jxc_and_dmi_switches_defaults():
    params = InputParameters.create("JXC")
    params.change_task("DMI")
    assert params.requested_task_name == "DMI"
    assert params.task_name == "DMI"
    assert params.TASK.DMI() and not params.TASK.JXC()
    params.change_task("JXC")
    assert params.requested_task_name == "JXC"
    assert params.task_name == "JXC"
    assert params.TASK.JXC() and not params.TASK.DMI()
