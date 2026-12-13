"""Tests for sparse YAML input presets."""
import numpy as np
import pytest
from ruamel.yaml import YAML

from ...common.warnings import DataValidityError
from ..input_parameters import InputParameters
from ..presets import PresetStore


def test_numbered_array_values_keep_indices_and_default(tmp_path):
    store = PresetStore(tmp_path)
    source = InputParameters.for_task("SCF")
    source.MODE.MDIR.set({"def": [0.0, 0.0, 1.0], 2: [1.0, 0.0, 0.0]})
    path = source.save_preset("directions", store=store)
    assert YAML(typ="safe").load(path)["parameters"]["MODE"]["MDIR"] == {
        "def": [0, 0, 1], 2: [1, 0, 0],
    }
    target = InputParameters.for_task("SCF")
    target.load_preset("directions", store=store)
    np.testing.assert_array_equal(target.MODE.MDIR[1], [0, 0, 1])
    np.testing.assert_array_equal(target.MODE.MDIR[2], [1, 0, 0])


def test_save_without_overwrite_preserves_concurrent_writer(tmp_path, monkeypatch):
    import os
    from pathlib import Path

    store = PresetStore(tmp_path)
    source = InputParameters.for_task("DOS")
    source.TAU.NKTAB = 350
    link = os.link
    winner = "version: 1\nparameters: {TAU: {NKTAB: 275}}\n"

    def link_after_other_writer(temporary, destination):
        Path(destination).write_text(winner, encoding="utf-8")
        link(temporary, destination)

    monkeypatch.setattr(os, "link", link_after_other_writer)
    with pytest.raises(FileExistsError, match="input_parameters:dos.mesh"):
        source.save_preset("mesh", store=store)
    path = store.resolve("mesh")
    assert path.read_text(encoding="utf-8") == winner
    assert list(path.parent.iterdir()) == [path]


def test_ambiguous_name_and_cross_schema_rejected(tmp_path):
    store = PresetStore(tmp_path)
    dos = InputParameters.for_task("DOS")
    scf = InputParameters.for_task("SCF")
    dos.save_preset("same", store=store)
    scf.save_preset("same", store=store)
    with pytest.raises(ValueError, match="ambiguous"):
        store.resolve("same")
    assert store.resolve("dos.same").name == "same.yaml"
    orphan = tmp_path / "task" / "removed_task" / "old.yaml"
    orphan.parent.mkdir(parents=True)
    orphan.write_text("version: 1\nparameters: {}\n")
    assert "task:removed_task.old" in store.list()
    store.resolve("task:removed_task.old").unlink()
    assert not orphan.exists()
    with pytest.raises(ValueError, match="Invalid"):
        dos.save_preset("../escape", store=store)
    with pytest.raises(FileNotFoundError, match="incompatible"):
        dos.load_preset("scf.same", store=store)


@pytest.mark.parametrize(("task", "flag", "default"), [
    ("DOS", "NOSYM", False),
])
def test_explicit_false_clears_flag_when_merging_or_replacing(tmp_path, task, flag, default):
    store = PresetStore(tmp_path)
    source = InputParameters.for_task(task)
    source.save_preset("untouched", store=store)
    source.CONTROL[flag].set(False)
    path = source.save_preset("disabled", store=store)
    assert YAML(typ="safe").load(path)["parameters"]["CONTROL"][flag] is False

    target = InputParameters.for_task(task)
    target.CONTROL[flag].set(True)
    target.load_preset("untouched", clear_first=False, store=store)
    assert target.CONTROL[flag]() is True
    target.load_preset("disabled", clear_first=False, store=store)
    assert target.CONTROL[flag]() is False

    target.load_preset("untouched", store=store)
    assert target.CONTROL[flag]() is default
    target.load_preset("disabled", store=store)
    assert target.CONTROL[flag]() is False


@pytest.mark.parametrize("clear_first", [False, True])
def test_null_assignments_are_omitted_when_applying_or_importing(tmp_path, monkeypatch, capsys, clear_first):
    from ase2sprkkr.input_parameters import presets as preset_module
    from ase2sprkkr_cli.commands import presets as command
    from argparse import ArgumentParser

    monkeypatch.setattr(preset_module, "user_preferences_directory", lambda: str(tmp_path))
    store = PresetStore()
    path = InputParameters.for_task("DOS").save_preset("direct", store=store)
    path.write_text(
        "version: 1\nparameters:\n"
        "  CONTROL: {NOSYM: null, NONMAG: false, PRINT: 0, ADSI: ''}\n"
        "  MODE: {SOC: {2: null}}\n"
        "  TAU: null\n"
    )
    if clear_first:
        parser = ArgumentParser()
        command.parser(parser)
        command.run(parser.parse_args(["create", "dos.imported", str(path)]), None)
        imported = store.resolve("dos.imported")
        capsys.readouterr()
        command.run(parser.parse_args(["show", "imported"]), None)
        assert "NONMAG: false" in capsys.readouterr().out
    else:
        imported = store.import_yaml("dos.imported", path)
    assert YAML(typ="safe").load(imported)["parameters"] == {
        "CONTROL": {"NONMAG": False, "PRINT": 0, "ADSI": ""},
    }

    for name in ("direct", "imported"):
        target = InputParameters.for_task("DOS")
        target.CONTROL.NOSYM = True
        target.CONTROL.NONMAG = True
        target.CONTROL.PRINT = 3
        target.CONTROL.ADSI = "custom"
        target.MODE.SOC[2] = 0.4
        target.TAU.NKTAB = 500
        target.load_preset(
            name, clear_first=clear_first, load_structural_info=True, store=store,
        )
        assert target.CONTROL.NOSYM() is (not clear_first)
        assert target.CONTROL.NONMAG() is False and target.CONTROL.NONMAG.is_set()
        assert target.CONTROL.PRINT() == 0 and target.CONTROL.PRINT.is_set()
        assert target.CONTROL.ADSI() == "" and target.CONTROL.ADSI.is_set()
        assert target.MODE.SOC[2] == (1.0 if clear_first else 0.4)
        assert target.TAU.NKTAB() == (250 if clear_first else 500)


@pytest.mark.parametrize(("clear_first", "load_structural_info"), [(True, False), (False, False), (True, True)])
def test_structural_info_and_unrelated_values(tmp_path, clear_first, load_structural_info):
    store = PresetStore(tmp_path)
    source = InputParameters.for_task("DOS")
    target = InputParameters.for_task("DOS")
    source_values = dict(DATASET="FROM_PRESET", ADSI="FROM", POTFIL="from.pot",
                         CLUTYPE="embedded", POTFIL_CLU="from.clu", SFNFIL="from.shp")
    target_values = dict(DATASET="CURRENT", ADSI="KEEP", POTFIL="keep.pot",
                         CLUTYPE="embedded", POTFIL_CLU="keep.clu", SFNFIL="keep.shp")
    source.ENERGY.NE.set(341)
    source.TAU.NKTAB.set(250)
    path = source.save_preset("mesh", store=store)
    assert path == tmp_path / "input_parameters" / "dos" / "mesh.yaml"
    assert YAML(typ="safe").load(path) == {
        "version": 1, "parameters": {"ENERGY": {"NE": [341]}, "TAU": {"NKTAB": 250}},
    }
    for params, values in ((source, source_values), (target, target_values)):
        for name, value in values.items():
            params.CONTROL[name].set(value)
    target.TAU.NKTAB.set(123)
    target.ENERGY.NE.set(444)
    target.CONTROL.PRINT.set(3)
    path = source.save_preset("with_paths", store=store)
    assert path == tmp_path / "input_parameters" / "dos" / "with_paths.yaml"
    target.load_preset("with_paths", clear_first=clear_first,
                       load_structural_info=load_structural_info, store=store)
    for name, expected in (source_values if load_structural_info else target_values).items():
        assert target.CONTROL[name]() == expected
    assert int(np.asarray(target.ENERGY.NE()).flat[0]) == 341
    assert target.TAU.NKTAB() == 250
    if clear_first:
        assert not target.CONTROL.PRINT.is_set()
        if not load_structural_info:
            # Lowercase structural keys are filtered the same way.
            path.write_text("version: 1\nparameters: {control: {dataset: other, NOSYM: false}}\n")
            target.CONTROL.NOSYM = True
            target.load_preset("with_paths", store=store)
            assert target.CONTROL.DATASET() == target_values["DATASET"]
            assert target.CONTROL.NOSYM() is False
    else:
        assert target.CONTROL.PRINT() == 3


@pytest.mark.parametrize(("document", "error_type", "message"), [
    ("version: [\n", ValueError, "Invalid preset YAML"),
    ("version: 2\nparameters: {}\n", ValueError, "Unsupported preset version"),
    ("version: 1\nparameters: {TAU: {}, TAU: {}}\n", ValueError, "Invalid preset YAML"),
    ("version: 1\nparameters: {CONTROL.DATASET: other}\n", ValueError, "grouped by section name"),
    ("version: 1\nparameters: {TAU: {NKTAB: 678}, ENERGY: {NE: NOT_A_NUMBER}}\n",
     DataValidityError, None),
])
def test_invalid_preset_keeps_all_existing_values(tmp_path, document, error_type, message):
    store = PresetStore(tmp_path)
    name = "task:dos.bad" if error_type is DataValidityError else "dos.bad"
    InputParameters.for_task("DOS").save_preset(name, store=store).write_text(document)
    target = InputParameters.for_task("DOS")
    target.ENERGY.NE.set(317)
    target.CONTROL.POTFIL.set("original.pot")
    target.TAU.NKTAB.set(345)
    before = target.as_dict(only_changed="explicit")
    with pytest.raises(error_type, match=message):
        target.load_preset("bad", store=store)
    assert target.as_dict(only_changed="explicit") == before


def test_scoped_storage_and_contextual_discovery(tmp_path):
    store = PresetStore(tmp_path)
    neutral = InputParameters.for_task("BSFEK")
    neutral.TAU.NKTAB.set(542)
    neutral.save_preset("common", store=store)
    assert (tmp_path / "input_parameters" / "bsf" / "common.yaml").is_file()

    ek = InputParameters.for_definition("BSF")
    assert ek.requested_task_name is None
    ek.ENERGY.NE.set([300])
    assert ek.task_name == "BSFEK"
    ek.save_preset("mesh", store=store)
    assert (tmp_path / "task" / "bsfek" / "mesh.yaml").is_file()

    kk = InputParameters.for_task("BSFKK")
    kk.ENERGY.NE.set([1])
    kk.TASK.NK1.set(211)
    kk.save_preset("mesh", store=store)
    assert (tmp_path / "task" / "bsfkk" / "mesh.yaml").is_file()

    assert store.list("input_parameters:bsf") == (
        "input_parameters:bsf.common",
        "task:bsfek.mesh",
        "task:bsfkk.mesh",
    )
    assert store.list("task:bsfkk") == (
        "input_parameters:bsf.common",
        "task:bsfkk.mesh",
    )
    with pytest.raises(ValueError, match="ambiguous"):
        store.resolve("mesh", definition="bsf")
    assert store.resolve("mesh", task="bsfkk").parent.name == "bsfkk"
    ip = InputParameters.for_definition("BSF")
    assert ip.requested_task_name is None
    ip.load_preset("task:bsfek.mesh", store=store)
    assert ip.task_name == "BSFEK"
    ip = InputParameters.for_definition("BSF")
    ip.ENERGY.NE.set([275])
    ip.load_preset("input_parameters:bsf.common", store=store)
    assert ip.task_name == ip.requested_task_name == "BSFEK"
    assert ip.TAU.NKTAB() == 542 and int(np.asarray(ip.ENERGY.NE()).flat[0]) > 1
    ip.ENERGY.NE.set([280])
    with pytest.raises(ValueError, match="specific task"):
        ip.save_preset("input_parameters:bsf.invalid", store=store)
    assert not (tmp_path / "input_parameters" / "bsf" / "invalid.yaml").exists()
    with pytest.raises(ValueError, match="Cannot save"):
        ip.save_preset("task:bsfkk.invalid", store=store)

    # A rejected merge must leave the neutral object available for replacement.
    ip = InputParameters.for_definition("BSF")
    ip.ENERGY.NE.set([3])
    ip.CONTROL.POTFIL.set("keep.pot")
    with pytest.raises(ValueError, match="Merging"):
        ip.load_preset("task:bsfkk.mesh", clear_first=False, store=store)
    assert ip.task_name == "BSFEK" and ip.requested_task_name is None
    assert int(np.asarray(ip.ENERGY.NE()).flat[0]) == 3
    assert ip.CONTROL.POTFIL() == "keep.pot"
    from ...common.configuration_transaction import ConfigurationTransaction

    with pytest.raises(RuntimeError, match="rollback"):
        with ConfigurationTransaction(ip):
            ip.load_preset("task:bsfkk.mesh", store=store)
            assert ip.requested_task_name == "BSFKK"
            raise RuntimeError("rollback")
    assert ip.task_name == "BSFEK" and ip.requested_task_name is None

    ip.load_preset("task:bsfkk.mesh", store=store)
    assert ip.task_name == ip.requested_task_name == "BSFKK"
    assert int(np.asarray(ip.ENERGY.NE()).flat[0]) == 1
    assert ip.TASK.NK1() == 211
    assert ip.CONTROL.POTFIL() == "keep.pot"

    ek = InputParameters.for_task("BSFEK")
    ek.ENERGY.NE.set([3])
    ek.CONTROL.POTFIL.set("keep.pot")
    before = ek.requested_task_name
    with pytest.raises(ValueError, match="explicitly requested"):
        ek.load_preset("task:bsfkk.mesh", required_task="BSFEK", store=store)
    assert ek.task_name == "BSFEK" and ek.requested_task_name == before
    assert int(np.asarray(ek.ENERGY.NE()).flat[0]) == 3
    assert ek.CONTROL.POTFIL() == "keep.pot"

    common = store.resolve("input_parameters:bsf.common")
    common.write_text("version: 1\nparameters: {ENERGY: {NE: [300]}}\n")
    with pytest.raises(ValueError, match="not neutral"):
        kk.load_preset("input_parameters:bsf.common", store=store)
    assert kk.task_name == "BSFKK"


def test_jxc_dmi_colliding_name_requires_explicit_scope(tmp_path):
    store = PresetStore(tmp_path)
    common = InputParameters.for_task("JXC")
    common.TAU.NKTAB.set(412)
    common.save_preset("input_parameters:jxc.shared", store=store)
    jxc = InputParameters.for_task("JXC")
    jxc.save_preset("task:jxc.shared", store=store)
    dmi = InputParameters.for_task("DMI")
    dmi.save_preset("task:dmi.dm", store=store)

    assert store.resolve("task:jxc.shared").parent.name == "jxc"
    assert store.resolve("input_parameters:jxc.shared").parent.name == "jxc"
    with pytest.raises(ValueError, match="ambiguous"):
        store.resolve("jxc.shared")
    with pytest.raises(ValueError, match="both a shared IPD"):
        store.list("jxc")
    assert store.list("input_parameters:jxc") == (
        "input_parameters:jxc.shared",
        "task:dmi.dm",
        "task:jxc.shared",
    )
