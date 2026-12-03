from unittest.mock import patch

import pytest
from ase.build import bulk

from .. import _preparation as preparation
from ...input_parameters.input_parameters import InputParameters
from ..calculator import SPRKKR


@pytest.mark.parametrize(
    ("input_parameters", "task", "should_add"),
    [
        ("SCF", None, True),
        ("DOS", None, False),
        ("SCF", "DOS", False),
        ("DOS", "SCF", True),
    ],
)
def test_auto_empty_spheres_only_for_effective_scf(
    tmp_path, input_parameters, task, should_add
):
    calculator = SPRKKR(atoms=bulk("Fe"), directory=tmp_path, empty_spheres="auto")
    with (
        patch.object(InputParameters, "set_from_atoms", autospec=True, side_effect=InputParameters.set_from_atoms) as derive,
        patch.object(preparation, "add_empty_spheres") as add_empty_spheres,
    ):
        parameters, _, _, _ = calculator.save_input(input_parameters=input_parameters, task=task)

    assert parameters.task_name == (task or input_parameters)
    assert bool(add_empty_spheres.call_count) is should_add
    # The mocked search adds no sites, so no task needs a second derivation.
    assert derive.call_count == 1
