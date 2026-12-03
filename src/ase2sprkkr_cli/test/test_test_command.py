import argparse
from types import SimpleNamespace

import pytest

from ase2sprkkr_cli.commands import test as test_command


@pytest.mark.parametrize(
    ("options", "expected"),
    [
        ([], []),
        *[pytest.param(argv, argv, marks=pytest.mark.smoke) for argv in (
            ["-k", "remote_executor_over_ssh or remote_executor_runs_psij_slurm_over_ssh"],
            ["test_remote.py", "-k", "remote", "--maxfail=1"],
        )],
        (["--smoke", "--fast", "-q", "-m", "not remote", "-k", "parsing", "--durations=10"],
         ["-q", "-k", "parsing", "--durations=10", "-m", "(smoke) and (not slow) and ((not remote))"]),
        (["--smoke"], ["-m", "(smoke)"]),
        (["--no-smoke"], ["-m", "(not smoke)"]),
        (["--fast"], ["-m", "(not slow)"]),
        (["--smoke", "--fast"], ["-m", "(smoke) and (not slow)"]),
        (["--no-smoke", "--fast"], ["-m", "(not smoke) and (not slow)"]),
    ],
)
def test_test_command_smoke_and_fast_flags(options, expected, monkeypatch):
    calls = []
    monkeypatch.setattr("subprocess.run", lambda argv: calls.append(argv) or SimpleNamespace(returncode=0))
    parser = argparse.ArgumentParser()
    test_command.parser(parser)
    args, remainder = parser.parse_known_args(options)
    getattr(args, test_command.unknowns).extend(remainder)
    with pytest.raises(SystemExit) as error:
        test_command.run(args, {})
    assert error.value.code == 0
    assert len(calls) == 1
    assert calls[0][1:3] == ["-m", "pytest"]
    assert calls[0][8:] == expected


def test_smoke_and_no_smoke_are_mutually_exclusive():
    parser = argparse.ArgumentParser()
    test_command.parser(parser)
    with pytest.raises(SystemExit) as error:
        parser.parse_args(["--smoke", "--no-smoke"])
    assert error.value.code == 2
