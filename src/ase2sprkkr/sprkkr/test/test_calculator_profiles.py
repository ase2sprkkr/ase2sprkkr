from types import SimpleNamespace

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


def test_calculator_uses_configured_default_profile(monkeypatch):
    configuration = fresh_profile_config(monkeypatch)
    configuration.profiles.set(
        {
            "local": {"executable_dir": "/local"},
            "cluster": {
                "mpi": 8,
                "mpi_warning": False,
                "executable_dir": "/cluster/sprkkr",
                "executable_suffix": ".x",
            }
        }
    )
    configuration.default_profile.set("cluster")

    calculator = SPRKKR()

    assert calculator.profile == SPRKKRProfile(
        executable_dir="/cluster/sprkkr",
        executable_suffix=".x",
        mpi=8,
        mpi_warning=False,
        name="cluster",
    )
    local = SPRKKR(profile="local").profile
    assert local.name == "local" and local.executable_dir == "/local"
    assert local.mpi == "auto" and local.mpi_warning is True
    assert local.with_overrides(mpi=2).name == "local"
    assert calculator.profile.with_overrides(mpi=4).name == "cluster"


def test_calculator_init_overrides_copy_explicit_profile(monkeypatch):
    fresh_profile_config(monkeypatch)
    profile = SPRKKRProfile(
        executable_dir="/old",
        executable_suffix=".old",
        mpi=2, name="created-by-caller",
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
        mpi=6, name="created-by-caller",
    )
    assert calculator.profile is not profile
    assert profile == SPRKKRProfile("/old", ".old", 2, name="created-by-caller")


def test_calculate_temporary_override_preserves_calculator_profile(monkeypatch):
    fresh_profile_config(monkeypatch)
    calculator = SPRKKR(profile=SPRKKRProfile("/calculator", ".calc", 1))
    profile = SPRKKRProfile("/cluster", ".x", 4)
    captured = []
    project = object()
    result = SimpleNamespace(task_name="DOS")
    assert calculator.project is None and not hasattr(calculator, "persistent")

    class Runner:
        state = RunState.FINISHED

        def run(self):
            return result

    def create_run(self, **kwargs):
        captured.append(kwargs)
        return Runner()

    monkeypatch.setattr(SPRKKR, "create_run", create_run)

    assert calculator.calculate(
        project=project, profile=profile,
        mpi=2,
        executable_dir="/override",
        executable_suffix=False,
    ) is result

    assert captured[-1]["project"] is project
    assert captured[-1]["profile"] == SPRKKRProfile("/override", False, 2)
    assert captured[-1]["profile"] is not profile
    assert profile == SPRKKRProfile("/cluster", ".x", 4)

    # The one-off override must not affect the next calculation.
    calculator.calculate()
    assert captured[-1]["profile"] is calculator.profile
    assert calculator.profile == SPRKKRProfile("/calculator", ".calc", 1)
