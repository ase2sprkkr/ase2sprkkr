"""ARPES task input parameters definition"""

from .shared.spec import spec_sections, spec_task_definition
from ..input_parameters_definitions import InputParametersDefinition


task = spec_task_definition("ARPES", experimental=False, output_reader="ARPES")


def definition():
    return InputParametersDefinition(
        "arpes", spec_sections("ARPES"),
        info="Angle resolved photoemission spectroscopy",
    )
