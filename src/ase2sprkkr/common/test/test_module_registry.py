from concurrent.futures import ThreadPoolExecutor
import importlib
import sys
from threading import Barrier, Thread

import pytest
from .registry_helpers import package as _package

from ..module_registry import (
    ModuleRegistry,
    RegistryDefinitionError,
    RegistryEntryNotFound,
)


def test_discovery_and_membership_do_not_import_modules(tmp_path, monkeypatch):
    package = _package(
        tmp_path,
        monkeypatch,
        "_ase2sprkkr_registry_lazy",
        {
            "alpha": "def value():\n    return 'called'\n",
            "beta": "value = object()\n",
            "_helper": "raise RuntimeError('private module imported')\n",
            "helper": "raise RuntimeError('must not be imported')\n",
        },
    )
    registry = ModuleRegistry(
        package,
        "value",
        aliases={"FIRST": "ALPHA"},
        include=lambda name: name != "helper",
    )

    assert registry.names() == ("ALPHA", "BETA", "FIRST")
    assert "alpha" in registry
    assert "first" in registry
    assert "helper" not in registry
    assert "_helper" not in registry
    with pytest.raises(RegistryEntryNotFound):
        registry["_helper"]
    assert "_ase2sprkkr_registry_lazy.alpha" not in sys.modules
    assert "_ase2sprkkr_registry_lazy.beta" not in sys.modules
    assert "_ase2sprkkr_registry_lazy.helper" not in sys.modules

    alpha = registry["alpha"]
    assert callable(alpha) and alpha() == "called"
    assert "_ase2sprkkr_registry_lazy._helper" not in sys.modules
    assert "_ase2sprkkr_registry_lazy.alpha" in sys.modules
    assert registry["FIRST"] is alpha
    assert "_ase2sprkkr_registry_lazy.beta" not in sys.modules

    # Loading a module must not resolve its exported value.
    class ImportOnlyRegistry(ModuleRegistry):
        def value_from_module(self, name, module):
            raise AssertionError("modules must not materialize registry values")

    modules = ImportOnlyRegistry(package, "value", include=lambda name: name != "helper").modules
    assert tuple(modules) == ("ALPHA", "BETA")
    assert modules["ALPHA"].__name__ == "_ase2sprkkr_registry_lazy.alpha"
    assert modules["BETA"] is sys.modules["_ase2sprkkr_registry_lazy.beta"]


def test_concurrent_first_lookup_imports_without_lock_and_materializes_factory_once(tmp_path, monkeypatch):
    package = _package(
        tmp_path,
        monkeypatch,
        "_ase2sprkkr_registry_concurrent",
        {
            "alpha": (
                "import time\n"
                "calls = 0\n"
                "def value():\n"
                "    global calls\n"
                "    calls += 1\n"
                "    time.sleep(0.05)\n"
                "    return object()\n"
            )
        },
    )
    registry = ModuleRegistry(package, "value", factory=True)
    original_import = importlib.import_module

    def checked_import(name, package=None):
        acquired = []

        def try_registry_lock():
            locked = registry._lock.acquire(timeout=1)
            acquired.append(locked)
            if locked:
                registry._lock.release()

        thread = Thread(target=try_registry_lock)
        thread.start()
        thread.join()
        assert acquired == [True]
        return original_import(name, package)

    monkeypatch.setattr(importlib, "import_module", checked_import)

    workers = 8
    start = Barrier(workers)

    def lookup():
        start.wait(timeout=5)
        return registry["alpha"]

    with ThreadPoolExecutor(max_workers=workers) as executor:
        values = list(executor.map(lambda _: lookup(), range(workers)))

    assert all(value is values[0] for value in values)
    assert sys.modules["_ase2sprkkr_registry_concurrent.alpha"].calls == 1


def test_registry_name_and_alias_validation(tmp_path, monkeypatch):
    class CollidingRegistry(ModuleRegistry):
        @staticmethod
        def normalize_name(name):
            return "COLLISION"

    package = _package(
        tmp_path,
        monkeypatch,
        "_ase2sprkkr_registry_alias_contracts",
        {"alpha": "value = object()\n", "beta": "value = object()\n"},
    )

    with pytest.raises(RegistryDefinitionError, match="Duplicate module registry key"):
        CollidingRegistry(package, "value").names()

    with pytest.raises(RegistryDefinitionError, match="Duplicate normalized registry alias"):
        ModuleRegistry(
            package, "value",
            aliases={"first": "alpha", "FIRST": "beta"},
        )

    with pytest.raises(RegistryDefinitionError, match="shadows a module"):
        ModuleRegistry(
            package, "value", aliases={"ALPHA": "BETA"},
        ).names()

    with pytest.raises(RegistryDefinitionError, match="not a canonical module"):
        ModuleRegistry(
            package, "value",
            aliases={"FIRST": "SECOND", "SECOND": "ALPHA"},
        ).names()

    registry = ModuleRegistry(
        package, "value", aliases={"FIRST": "ALPHA"},
    )
    with pytest.raises(TypeError):
        registry.aliases["FIRST"] = "OTHER"


def test_tolerant_enumeration_skips_broken_modules_once(tmp_path, monkeypatch):
    from ..module_registry import RegistryLoadWarning

    package = _package(
        tmp_path,
        monkeypatch,
        "_ase2sprkkr_registry_tolerant",
        {
            "valid": "value = 42\n",
            "missing_export": "other = 0\n",
            "import_failure": "import _missing_registry_dependency\n",
            "factory_failure": (
                "def value():\n"
                "    raise ValueError('broken factory')\n"
            ),
        },
    )
    registry = ModuleRegistry(package, "value", factory=True)

    assert set(registry.names()) == {
        "VALID", "MISSING_EXPORT", "IMPORT_FAILURE", "FACTORY_FAILURE"
    }
    assert "_ase2sprkkr_registry_tolerant.valid" not in sys.modules
    assert list(registry.iter_valid_values(names=["VALID"])) == [42]
    for name in ("missing_export", "import_failure", "factory_failure"):
        assert f"_ase2sprkkr_registry_tolerant.{name}" not in sys.modules
    with pytest.warns(RegistryLoadWarning) as recorded:
        assert list(registry.iter_valid_values()) == [42]
    assert len(recorded) == 3
    messages = "\n".join(str(item.message) for item in recorded)
    assert "MISSING_EXPORT" in messages.upper()
    assert "IMPORT_FAILURE" in messages.upper()
    assert "FACTORY_FAILURE" in messages.upper()

    import warnings
    with warnings.catch_warnings(record=True) as repeated:
        warnings.simplefilter("always")
        assert list(registry.iter_valid_values()) == [42]
    assert not repeated

    with pytest.raises(RegistryEntryNotFound):
        registry["MISSING"]
    class BrokenRegistry(ModuleRegistry):
        def prepare_value(self, name, module, value):
            raise KeyError("programming error")

    with pytest.raises(KeyError, match="programming error"):
        BrokenRegistry(package, "value", factory=True)["VALID"]

    with pytest.raises(RegistryDefinitionError, match="required export"):
        registry["MISSING_EXPORT"]
    with pytest.raises(ModuleNotFoundError) as caught:
        registry["IMPORT_FAILURE"]
    assert caught.value.name == "_missing_registry_dependency"
    with pytest.raises(ValueError, match="broken factory"):
        registry["FACTORY_FAILURE"]
