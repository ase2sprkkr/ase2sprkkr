"""Tests for sparse YAML input presets."""
import numpy as np
import pytest
from ruamel.yaml import YAML

from ...common.warnings import DataValidityError
from ..input_parameters import InputParameters
from ..presets import PresetStore


@pytest.mark.parametrize("clear_first", (False, True))
def test_sparse_save_and_load(tmp_path, clear_first):
    store = PresetStore(tmp_path)
    source = InputParameters.for_task("DOS")
    source.ENERGY.NE.set(341)
    source.TAU.NKTAB.set(250)
    path = source.save_preset("mesh", store=store)
    assert path == tmp_path / "input_parameters" / "dos" / "mesh.yaml"
    assert YAML(typ="safe").load(path) == {
        "version": 1, "parameters": {"ENERGY": {"NE": [341]}, "TAU": {"NKTAB": 250}},
    }
    target = InputParameters.for_task("DOS")
    target.TAU.NKTAB.set(123)
    target.ENERGY.NE.set(444)
    target.CONTROL.PRINT.set(3)
    target.load_preset("mesh", clear_first=clear_first, store=store)
    assert int(np.asarray(target.ENERGY.NE()).flat[0]) == 341
    assert target.TAU.NKTAB() == 250
    if clear_first:
        assert not target.CONTROL.PRINT.is_set()
    else:
        assert target.CONTROL.PRINT() == 3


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


def test_invalid_fragment_is_atomic(tmp_path):
    store = PresetStore(tmp_path)
    path = InputParameters.for_task("DOS").save_preset("task:dos.bad", store=store)
    path.write_text(
        "version: 1\nparameters: {TAU: {NKTAB: 678}, ENERGY: {NE: NOT_A_NUMBER}}\n"
    )
    target = InputParameters.for_task("DOS")
    target.TAU.NKTAB = 345
    before = target.as_dict(only_changed="explicit")
    with pytest.raises(DataValidityError):
        target.load_preset("bad", store=store)
    assert target.as_dict(only_changed="explicit") == before


@pytest.mark.parametrize(("task", "flag", "default"), [
    ("DOS", "NOSYM", False),
    ("POSANI", "RDTAU", True),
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
def test_null_assignments_are_omitted_when_applying_or_importing(tmp_path, clear_first):
    store = PresetStore(tmp_path)
    path = InputParameters.for_task("DOS").save_preset("direct", store=store)
    path.write_text(
        "version: 1\nparameters:\n"
        "  CONTROL: {NOSYM: null, NONMAG: false, PRINT: 0, ADSI: ''}\n"
        "  MODE: {SOC: {2: null}}\n"
        "  TAU: null\n"
    )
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
    for params, values in ((source, source_values), (target, target_values)):
        for name, value in values.items():
            params.CONTROL[name].set(value)
    source.ENERGY.NE.set(419)
    source.save_preset("with_paths", store=store)
    target.TAU.NKTAB.set(681)
    target.load_preset("with_paths", clear_first=clear_first,
                       load_structural_info=load_structural_info, store=store)
    for name, expected in (source_values if load_structural_info else target_values).items():
        assert target.CONTROL[name]() == expected
    assert int(np.asarray(target.ENERGY.NE()).flat[0]) == 419
    assert target.TAU.NKTAB() == (250 if clear_first else 681)


def test_structural_info_filter_handles_case_insensitive_yaml_keys(tmp_path):
    store = PresetStore(tmp_path)
    source = InputParameters.for_task("DOS")
    path = source.save_preset("mesh", store=store)
    path.write_text(
        "version: 1\nparameters: {control: {dataset: other, NOSYM: false}}\n"
    )
    source.CONTROL.DATASET = "original"
    source.CONTROL.NOSYM = True
    source.load_preset("mesh", store=store)
    assert source.CONTROL.DATASET() == "original"
    assert source.CONTROL.NOSYM() is False


@pytest.mark.parametrize(("document", "error"), [
    ("version: [\n", "Invalid preset YAML"),
    ("version: 2\nparameters: {}\n", "Unsupported preset version"),
    ("version: 1\nparameters: {TAU: {}, TAU: {}}\n", "Invalid preset YAML"),
    ("version: 1\nparameters: {CONTROL.DATASET: other}\n", "grouped by section name"),
])
def test_malformed_preset_keeps_all_existing_values(tmp_path, document, error):
    store = PresetStore(tmp_path)
    source = InputParameters.for_task("DOS")
    source.save_preset("bad", store=store)
    store.resolve("dos.bad").write_text(document)
    target = InputParameters.for_task("DOS")
    target.ENERGY.NE.set(317)
    target.CONTROL.POTFIL.set("original.pot")
    with pytest.raises(ValueError, match=error):
        target.load_preset("bad", store=store)
    assert int(np.asarray(target.ENERGY.NE()).flat[0]) == 317
    assert str(target.CONTROL.POTFIL()) == "original.pot"


def test_scoped_storage_and_contextual_discovery(tmp_path):
    store = PresetStore(tmp_path)
    neutral = InputParameters.for_task("BSFEK")
    neutral.TAU.NKTAB.set(542)
    neutral.save_preset("common", store=store)
    assert (tmp_path / "input_parameters" / "bsf" / "common.yaml").is_file()

    ek = InputParameters.for_task("BSFEK")
    ek.ENERGY.NE.set([300])
    ek.save_preset("mesh", store=store)
    assert (tmp_path / "task" / "bsfek" / "mesh.yaml").is_file()

    kk = InputParameters.for_task("BSFKK")
    kk.ENERGY.NE.set([1])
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


@pytest.mark.parametrize("mode", ("replace", "merge", "required"))
def test_task_preset_switches_effective_task_only_on_allowed_replace(tmp_path, mode):
    store = PresetStore(tmp_path)
    kk = InputParameters.for_task("BSFKK")
    kk.ENERGY.NE.set([1])
    kk.TASK.NK1.set(211)
    kk.save_preset("task:bsfkk.fermi", store=store)
    ip = InputParameters.for_task("BSFEK") if mode == "required" else InputParameters.for_definition("BSF")
    ip.ENERGY.NE.set([3])
    ip.CONTROL.POTFIL.set("keep.pot")
    before = ip.requested_task_name
    if mode == "replace":
        ip.load_preset("task:bsfkk.fermi", store=store)
        assert ip.task_name == ip.requested_task_name == "BSFKK"
        assert int(np.asarray(ip.ENERGY.NE()).flat[0]) == 1
        assert ip.TASK.NK1() == 211
    else:
        kwargs = dict(clear_first=False) if mode == "merge" else dict(required_task="BSFEK")
        with pytest.raises(ValueError, match="Merging" if mode == "merge" else "explicitly requested"):
            ip.load_preset("task:bsfkk.fermi", store=store, **kwargs)
        assert ip.task_name == "BSFEK"
        assert ip.requested_task_name == before
        assert int(np.asarray(ip.ENERGY.NE()).flat[0]) == 3
    assert ip.CONTROL.POTFIL() == "keep.pot"


def test_neutral_scope_preserves_current_effective_task_after_reset(tmp_path):
    store = PresetStore(tmp_path)
    neutral = InputParameters.for_definition("BSF")
    neutral.TAU.NKTAB.set(504)
    neutral.save_preset("input_parameters:bsf.shared", store=store)
    ip = InputParameters.for_definition("BSF")
    ip.ENERGY.NE.set([275])
    assert ip.requested_task_name is None
    ip.load_preset("input_parameters:bsf.shared", store=store)
    assert ip.task_name == "BSFEK"
    assert ip.requested_task_name == "BSFEK"
    assert ip.TAU.NKTAB() == 504
    assert int(np.asarray(ip.ENERGY.NE()).flat[0]) > 1


def test_neutral_scope_rejects_task_selecting_values(tmp_path):
    store = PresetStore(tmp_path)
    ek = InputParameters.for_task("BSFEK")
    ek.ENERGY.NE.set([280])
    with pytest.raises(ValueError, match="specific task"):
        ek.save_preset("input_parameters:bsf.invalid", store=store)
    assert not (tmp_path / "input_parameters" / "bsf" / "invalid.yaml").exists()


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


def test_wrong_scope_cannot_mask_wrong_effective_task(tmp_path):
    store = PresetStore(tmp_path)
    ek = InputParameters.for_task("BSFEK")
    ek.ENERGY.NE.set([220])
    with pytest.raises(ValueError, match="Cannot save"):
        ek.save_preset("task:bsfkk.invalid", store=store)


def test_modified_ipd_preset_is_revalidated_on_load(tmp_path):
    store = PresetStore(tmp_path)
    source = InputParameters.for_definition("BSF")
    source.TAU.NKTAB.set(550)
    source.save_preset("input_parameters:bsf.neutral", store=store)
    store.resolve("input_parameters:bsf.neutral").write_text(
        "version: 1\nparameters: {ENERGY: {NE: [300]}}\n"
    )
    target = InputParameters.for_task("BSFKK")
    assert target.task_name == "BSFKK"
    with pytest.raises(ValueError, match="not neutral"):
        target.load_preset("input_parameters:bsf.neutral", store=store)
    assert target.task_name == "BSFKK"


def test_task_inferred_from_ne_controls_automatic_scope(tmp_path):
    store = PresetStore(tmp_path)
    source = InputParameters.for_definition("BSF")
    assert source.requested_task_name is None
    source.ENERGY.NE.set([2])
    assert source.task_name == "BSFEK"
    source.save_preset("from_ne", store=store)
    assert (tmp_path / "task" / "bsfek" / "from_ne.yaml").is_file()

    target = InputParameters.for_definition("BSF")
    assert target.requested_task_name is None
    target.load_preset("task:bsfek.from_ne", store=store)
    assert target.task_name == "BSFEK"
