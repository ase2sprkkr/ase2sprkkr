import argparse

import pytest

from ase2sprkkr_cli.commands import info as info_command


@pytest.mark.parametrize("argv,tasks,files,executables", [
    ([], True, True, False),
    (["--task"], True, False, False),
    (["--executables"], False, False, True),
    (["--task", "--executables"], True, False, True),
])
def test_info_sections(capsys, argv, tasks, files, executables):
    parser = argparse.ArgumentParser()
    info_command.parser(parser)
    args = parser.parse_args(argv)
    assert args.executables is executables
    info_command.run(args, None)
    output = capsys.readouterr().out
    assert ("The known SPRKKR tasks" in output) is tasks
    assert ("Known SPR-KKR structured result files" in output) is files
    assert ("Known SPR-KKR executables" in output) is executables
    if executables:
        assert all(word in output for word in ("Executable", "Default reader", "kkrscf", "kkrspec", "SPEC"))
    if tasks and files:
        heading = "  Experimental tasks\n  ~~~~~~~~~~~~~~~~~~"
        regular, experimental = output.split(heading)
        assert all(task in regular for task in ("SCF", "BSFEK", "BSFKK"))
        assert all(task in experimental for task in ("AES", "DMI", "PLOTSFN"))
        assert " (experimental)" not in output
        info_command.run(parser.parse_args(["--task=dmi"]), None)
        filtered = capsys.readouterr().out
        assert heading in filtered and "DMI" in filtered
