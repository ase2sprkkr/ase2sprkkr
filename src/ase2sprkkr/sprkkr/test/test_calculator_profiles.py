from types import SimpleNamespace

import pytest

from ase2sprkkr.configuration import definition
from kkrunner.runs import RunState
from ase2sprkkr.profiles import ProfilesConfigurationContainer
from ase2sprkkr.sprkkr import profile as profile_module
from ase2sprkkr.sprkkr.calculator import SPRKKR
from ase2sprkkr.sprkkr.profile import SPRKKRProfile


def fresh_profile_config(monkeypatch):
    configuration = definition.create_object()
    monkeypatch.setattr(profile_module, "config", configuration)
    monkeypatch.setattr(
        ProfilesConfigurationContainer,
        "_ase_config",
        staticmethod(lambda: None),
    )
    return configuration


@pytest.mark.parametrize("selected", (None, "cluster", "local"))
def test_calculator_uses_configured_profile(monkeypatch, selected):
    configuration = fresh_profile_config(monkeypatch)
    configuration.profiles.set({
        "local": {"executable_dir": "/local"},
        "cluster": {"mpi": 8, "mpi_warning": False,
                    "executable_dir": "/cluster/sprkkr", "executable_suffix": ".x"},
    })
    configuration.default_profile.set("local" if selected == "cluster" else "cluster")
    calculator = SPRKKR(**({"profile": selected} if selected is not None else {}))
    if selected == "local":
        assert calculator.profile.name == "local"
        assert calculator.profile.executable_dir == "/local"
        assert calculator.profile.mpi == "auto"
        assert calculator.profile.mpi_warning is True
    else:
        assert calculator.profile == SPRKKRProfile(
            executable_dir="/cluster/sprkkr", executable_suffix=".x",
            mpi=8, mpi_warning=False, name="cluster",
        )


def test_calculator_init_overrides_copy_explicit_profile(monkeypatch):
    fresh_profile_config(monkeypatch)
    profile = SPRKKRProfile(
        executable_dir="/old",
        executable_suffix=".old",
        mpi=2,
    )

    calculator = SPRKKR(
        profile=profile,
        executable_dir="/new",
        executable_suffix=".new",
        mpi=6,
    )

    assert calculator.profile == SPRKKRProfile(
        executable_dir="/new",
        executable_suffix=".new",
        mpi=6,
    )
    assert calculator.profile is not profile
    assert profile == SPRKKRProfile("/old", ".old", 2)


def test_calculate_temporary_override_preserves_calculator_profile(monkeypatch):
    fresh_profile_config(monkeypatch)
    calculator = SPRKKR(profile=SPRKKRProfile("/calculator", ".calc", 1))
    profile = SPRKKRProfile("/cluster", ".x", 4)
    captured = []

    class Runner:
        state = RunState.FINISHED

        def run(self):
            return SimpleNamespace(task_name="DOS")

    def create_run(self, **kwargs):
        captured.append(kwargs["profile"])
        return Runner()

    monkeypatch.setattr(SPRKKR, "create_run", create_run)

    calculator.calculate(
        profile=profile,
        mpi=2,
        executable_dir="/override",
        executable_suffix=False,
    )

    assert captured[-1] == SPRKKRProfile("/override", False, 2)
    assert captured[-1] is not profile
    assert profile == SPRKKRProfile("/cluster", ".x", 4)

    # The one-off override must not affect the next calculation.
    calculator.calculate()
    assert captured[-1] is calculator.profile
    assert calculator.profile == SPRKKRProfile("/calculator", ".calc", 1)


