import os

import pytest

from ase2sprkkr import configuration
from ase2sprkkr.configuration import definition
from ase2sprkkr.configuration_migration import (
    clean_legacy_configuration,
    load_legacy_configuration,
)


@pytest.mark.parametrize("config_import", [
    "from ase2sprkkr import config",
    "from ase2sprkkr.configuration import config",
    "import ase2sprkkr; config = ase2sprkkr.config",
])
@pytest.mark.parametrize("fail", [False, True])
def test_migration_isolates_all_public_config_imports(tmp_path, config_import, fail):
    before = configuration.config.running.print_output()
    requested = before is False
    source = tmp_path / "__init__.py"
    source.write_text(
        f"{config_import}\n"
        f"import os; assert os.getpid() != {os.getpid()}\n"
        f"config.running.print_output = {requested!r}\n"
        + ("raise ValueError('injected hook failure')\n" if fail else "")
    )

    if fail:
        with pytest.raises(RuntimeError, match="injected hook failure"):
            load_legacy_configuration(source, definition)
    else:
        migrated = load_legacy_configuration(source, definition)
        assert migrated.running.print_output() is requested
    assert configuration.config.running.print_output() == before


def test_clean_legacy_configuration_removes_comments_and_extra_blank_lines(tmp_path):
    path = tmp_path / "__init__.py"
    expected = (
        "# ASE2SRPKKR configuration file\n"
        "# -------------------------------\n"
        "\n"
        "# Please, DO NOT comment the following line.\n"
        "from ase2sprkkr import InputParameters\n"
        "InputParameters.definitions['ARPES'].mpi = False\n"
        "\n"
        "# This file is pure python and it is executed when ase2sprkkr is imported.\n"
        "# Place it into the following path:\n"
        "# /home/user/.config/ase2sprkkr/__init__.py\n"
        "\n"
        "# Set to False if MPI should not be used. Or set to the number of processor,\n"
        "# or just command line to run mpi programm, e.g.: [ '/usr/bin/mpiexec', '-n', '4' ]\n"
        "# config.running.mpi = []\n"
        "\n"
        "# You can change the verbosity of the output by setting the following to False or True\n"
        "# config.running.print_output = 'info'\n"
        "\n"
        "value = 42\n"
    )

    dynamic = "if enabled:\n    config.running.mpi = 8\n"
    imported = "from ase2sprkkr.configuration import config\n"
    # Retain exactly the non-migrated source above, with removable native
    # options inserted between its existing comment blocks.
    source = expected.replace("from ase2sprkkr import InputParameters\n",
                              imported + dynamic + "from ase2sprkkr import InputParameters\n")
    source = source.replace("# Set to False if MPI should not be used.",
        '# Executable suffix\nconfig.executables.suffix = "" # "8.6"\n\n'
        '# Executable directory\nconfig.executables.dir = "/opt/sprkkr"\n\n'
        '# Empty spheres\nconfig.running.empty_spheres = False\n\n'
        '# Set to False if MPI should not be used.')
    source = source.replace("# You can change the verbosity",
        "# MPI configuration\nconfig.running.mpi = [\n    'mpirun', '-n', '4',\n]\n\n"
        "# You can change the verbosity")
    source = source.replace("value = 42\n",
        '# Authentication token\nconfig.nomad.token = "TOKEN"\n\nvalue = 42\n')
    path.write_text(source, encoding="utf8")

    assert clean_legacy_configuration(path) == 5
    with_dynamic = expected.replace("from ase2sprkkr import InputParameters\n",
                                    imported + dynamic + "from ase2sprkkr import InputParameters\n")
    assert path.read_text(encoding="utf8") == with_dynamic
    path.write_text(with_dynamic.replace(dynamic, ""), encoding="utf8")
    assert clean_legacy_configuration(path) == 0
    assert path.read_text(encoding="utf8") == expected
