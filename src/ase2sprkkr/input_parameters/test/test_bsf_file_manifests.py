import os

import pytest

from ase2sprkkr.input_parameters.input_parameters import InputParameters


@pytest.mark.parametrize("task", ["BSFEK", "BSFKK"])
def test_bsf_aliases_share_native_output_manifest(task, tmp_path):
    parameters = InputParameters.create(task)
    parameters.CONTROL.DATASET = "manifest_test"

    assert tuple(os.path.basename(os.fspath(path)) for path in parameters.output_files(tmp_path)) == (
        "manifest_test_BLOCHSF.bsf",
        "manifest_test_BLOCHSF_spol.bsf",
    )

def test_unknown_task_or_definition_still_fails():
    from ase2sprkkr.common.module_registry import RegistryEntryNotFound

    with pytest.raises(ValueError):
        InputParameters.create("DOES_NOT_EXIST")
