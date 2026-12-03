"""Cold-import boundaries and public-root API compatibility."""
from __future__ import annotations

import os
import subprocess
import sys

def test_root_import_does_not_eagerly_load_calculator_or_ase4_plugins():
    code = r"""
import sys
import ase2sprkkr
assert "ase2sprkkr.sprkkr.calculator" not in sys.modules
assert "ase2sprkkr.outputs.task_result" not in sys.modules
assert "ase._4.plugins" not in sys.modules
assert "SPRKKR" in dir(ase2sprkkr)
assert "TaskResult" in dir(ase2sprkkr)
import pytest
from ase2sprkkr.input_parameters.input_parameters import InputParameters
from ase2sprkkr.outputs import (
    FileAttribution, OutputOnlyResult, ProjectResultUnavailableError,
    TaskResult, UnrecoverableProjectResultError,
)
assert ase2sprkkr.FileAttribution is FileAttribution
assert issubclass(OutputOnlyResult, TaskResult)
assert issubclass(UnrecoverableProjectResultError, ProjectResultUnavailableError)
assert set(FileAttribution.__members__) == {"UNKNOWN", "NOT_THIS_RESULT", "LIKELY", "VERIFIED"}
from ase2sprkkr.potentials.potential_base import Potential
from ase2sprkkr.potentials.potentials import PeriodicPotential
from ase2sprkkr.potentials.cluster_potentials import EmbeddedPotential, ClusterPotential
from ase2sprkkr.result_files import ResultFile
from ase2sprkkr.sprkkr.calculator import SPRKKR
from ase2sprkkr.sprkkr.sprkkr_atoms import SPRKKRAtoms

for key, expected in (
    ("SPRKKR", SPRKKR),
    ("InputParameters", InputParameters),
    ("Potential", Potential),
    ("PeriodicPotential", PeriodicPotential),
    ("EmbeddedPotential", EmbeddedPotential),
    ("ClusterPotential", ClusterPotential),
    ("ResultFile", ResultFile),
    ("TaskResult", TaskResult),
    ("SPRKKRAtoms", SPRKKRAtoms),
):
    assert getattr(ase2sprkkr, key) is expected

assert ase2sprkkr.promote_ase_atoms == SPRKKRAtoms.promote_ase_atoms
with pytest.warns(DeprecationWarning, match=r"ase2sprkkr\.OutputFile is deprecated"):
    assert ase2sprkkr.OutputFile is ResultFile
from ase2sprkkr.result_files.output_files import OutputFile
assert OutputFile is ResultFile
import importlib
with pytest.warns(DeprecationWarning):
    importlib.import_module("ase2sprkkr.output_files")
"""
    env = dict(os.environ, ASE2SPRKKR_NO_USER_PROFILE="1")
    process = subprocess.run(
        [sys.executable, "-c", code],
        env=env, capture_output=True, text=True, check=False,
    )
    assert process.returncode == 0, process.stdout + process.stderr
