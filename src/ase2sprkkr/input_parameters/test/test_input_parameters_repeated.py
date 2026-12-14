import re

import numpy as np
import pyparsing as pp
import pytest

from ...common import grammar_types as gt
from ...common.grammar import generate_grammar
from ...common.warnings import DataValidityError, DataValidityWarning
from ...common.dangerous_values import DangerousValue
from ...common.configuration_transaction import ConfigurationTransaction
from ...common.generated_configuration_definitions import Length, LengthMismatchWarning
from ...common.configuration_definitions import switch
from ...common.configuration_expressions import And, Equal
from .. import input_parameters_definitions as cd
from ._pytest_helpers import as_array, assert_equal, assert_not_valid, assert_parse

V = cd.InputValueDefinition


def compact(value):
    return re.sub(r"\s+", " ", value).strip()


def test_set_values():
    definition = cd.InputParametersDefinition.definition_from_dict({"ENERGY": [
        V("NE", gt.SetOf(int, min_length=1)), V("Ime", 0.0), V("ENERGY", 0.0),
    ]})
    parameters = definition.create_object()

    parameters.set({"ENERGY.Ime": 5.0, "NE": 10, "ENERGY": 7.0})
    assert parameters.find("energy") is parameters.ENERGY.ENERGY
    assert parameters.find("energy.ime") is parameters.ENERGY.Ime
    assert parameters.get_member("ENERGY") is parameters.ENERGY
    assert parameters.get_member("energy.ime") is parameters.ENERGY.Ime
    accept = lambda member: member._definition.accept_value(6.0)
    assert parameters.get_member("ENERGY", accept=accept) is parameters.ENERGY.ENERGY
    assert next(parameters.get_members("ENERGY", accept=accept)) is parameters.ENERGY.ENERGY
    with pytest.raises(KeyError, match="MISSING"):
        parameters.find("MISSING")

    assert parameters.ENERGY.Ime() == 5.0
    assert_equal(parameters.ENERGY.NE(), 10)
    assert parameters.ENERGY.ENERGY() == 7.0
    parameters.set("ENERGY", 6.0)
    assert parameters.ENERGY.ENERGY() == 6.0

    parameters.set("ENERGY.ENERGYY", 7.0, unknown="ignore")
    assert "ENERGYY" not in parameters.ENERGY
    with pytest.raises(KeyError):
        parameters.set("ENERGY.ENERGYY", 7.0, unknown="fail")
    parameters.ENERGY.set("ENERGYY", 7.0, unknown="add")
    assert parameters.ENERGY.ENERGYY() == 7.0


@pytest.mark.parametrize(("vector", "numbered", "ordered", "values"), [
    (False, False, False, [2]),
    (False, False, False, [2, 5, 8]),
    (False, False, True, [2, 5, 8]),
    (False, True, True, [2, 5, 8]),
    (True, False, False, [[2, 3], [5, 9], [8, 16]]),
    (True, True, False, [[2, 3], [5, 9], [8, 16]]),
])
def test_repeated_value_roundtrip(vector, numbered, ordered, values):
    member = V("B", gt.Array(int, length=2) if vector else 2).copy(
        is_repeated=V.Repeated.NUMBERED if numbered else True)
    definition = cd.InputParametersDefinition.definition_from_dict(
        {"ENERGY": [V("A", 1), member, V("C", 3)]}
    )
    definition["ENERGY"].force_order = ordered
    entries = [" ".join(map(str, v)) if vector else str(v) for v in values]
    text = "ENERGY A=3\n    " + "\n    ".join(
        f"B{i + 1 if numbered else ''}={v}" for i, v in enumerate(entries)
    ) + "\n    C=77"
    parameters = definition.read_from_string(text)
    assert parameters.ENERGY.B().dtype == np.dtype(int)
    assert_equal(parameters.to_dict(), {"ENERGY": {"A": 3, "B": np.asarray(values), "C": 77}})
    assert compact(parameters.ENERGY.to_string()) == compact(text)
    if numbered and vector:
        assert_not_valid(re.sub(r"B\d=", "B=", text), definition.grammar())
    if numbered and not vector:
        assert_parse("ENERGY A=3 B1=2 B3=5 B2=8 C=77",
                     {"ENERGY": {"A": 3, "B": [2, 8, 5], "C": 77}}, definition.grammar())


@pytest.mark.parametrize("mode, storage", [(True, np.ndarray), ("LIST", list)])
def test_repeated_collection_contract(mode, storage):
    definition = cd.InputParametersDefinition.definition_from_dict(
        {"ENERGY": [V("VALUE", int, default_value=7, is_repeated=mode)]})
    option = definition.create_object().ENERGY.VALUE
    assert isinstance(option(), storage) and option()[0] == 7
    values = np.array([1, 2])
    option.set(values)
    original = option()
    if mode is True:
        assert original is values
    option[0] = 5
    assert option() is original
    if mode is True:
        with pytest.raises(DataValidityError):
            option.set([2**100])
        with pytest.raises(DataValidityError):
            option[0] = 2**100
        # A result override need not have the canonical occurrence dtype.
        option.result = np.array([1, 2], dtype=np.float32)
        with pytest.raises(DataValidityError, match="cannot be stored"):
            option[0] = 2**24 + 1
        assert_equal(option(), [1, 2])
        option.clear_result()
        assert_equal(option(), [5, 2])
        original.flags.writeable = False
        option[0] = 6
        assert option() is not original and option().flags.writeable
        assert_equal(option(), [6, 2])
        original = option()
    expected = [option()[0], 8]
    option[:0:-1] = 8
    for key in (slice(0), [], np.array([], dtype=int), [False, False]):
        option[key] = "invalid"
    with pytest.raises(IndexError):
        option[[2]] = 8
    assert option() is original
    assert_equal(option(), expected)
    with ConfigurationTransaction(option) as transaction, transaction.savepoint() as savepoint:
        option[[0, 1]] = 4
        savepoint.rollback()
    assert_equal(option(), expected)
    option.set_dangerous("bad", index=0)
    assert option(allow_dangerous=False) is None
    option[:] = 9
    assert not option.is_dangerous()
    assert_equal(option(), [9, 9])
    option.set(DangerousValue("invalid"))
    assert option.is_dangerous() and list(option()) == ["invalid"]


def test_array_storage_boundaries():
    vector = gt.Array(int, length=2, after_convert=lambda _, value:
                      np.array([int(v) if v >= 0 else 2**100 for v in value], dtype=object))
    repeated = V("REPEATED", vector, default_value=[-1, 2], is_repeated=True).create_object()
    with pytest.raises(ValueError, match="cannot be stored"):
        repeated()
    section = cd.InputParametersDefinition.definition_from_dict({"ENERGY": [
        V("ARRAY", gt.Array(vector), default_value=[[1, 2]]),
        V("NARROW", gt.Array(int, after_convert=lambda _, value: value.astype(np.int32))),
        V("VALUES", gt.Array(int, as_list=True, length=3)),
    ]}).create_object().ENERGY
    narrow = section.NARROW
    narrow.set([1, 2])
    with pytest.raises(DataValidityError, match="cannot be stored"):
        narrow[0] = 2**40
    assert_equal(narrow(), [1, 2])

    listed = section.VALUES
    listed.set([1, 2, 3])
    listed[1:] = 4
    assert listed() == [1, 4, 4]
    option = section.ARRAY
    with pytest.raises(DataValidityError, match="cannot be stored"):
        option[0] = [-1, 2]
    with ConfigurationTransaction.use(option, retain_invalid="all", report_invalid="ignore") as transaction:
        for invalid in ("invalid", DangerousValue("invalid")):
            assert not option.stage(transaction, invalid, key=0)
    assert_equal(option(), [[1, 2]])
    option.set(DangerousValue("invalid"))
    with pytest.raises(DataValidityError, match="whole option"):
        option[0] = [1, 2]
    assert option.is_dangerous() and option() == "invalid"


def test_repeated_index_growth():
    fills = iter((5, 6))
    section = cd.InputParametersDefinition.definition_from_dict({"ENERGY": [
        V("A", gt.Integer(after_convert=lambda _, value: value + 1),
          is_repeated="LIST", default_value=1, item_default=lambda option: next(fills)),
        V("B", int, is_repeated="NUMBERED", repeated_count=(2, 3)),
    ]}).create_object().ENERGY
    section.A[3] = 8
    assert section.A() == [2, 6, 7, 9]

    with pytest.warns(DataValidityWarning, match="between 2 and 3"):
        section.B[0,] = 1
        with pytest.raises(DataValidityError, match="between 2 and 3") as caught:
            section.B.validate("save")
        assert caught.value.paths == (("ENERGY", "B"),)
        with pytest.raises(DataValidityError, match="item_default"):
            section.B[2] = 4
    np.testing.assert_array_equal(section.B(), [1])
    section.B[1] = DangerousValue("invalid")
    section.B[2] = 3
    assert section.B() == [1, "invalid", 3]
    section.B[-2] = 2
    np.testing.assert_array_equal(section.B(), [1, 2, 3])
    with pytest.raises(DataValidityError, match="between 2 and 3"):
        section.B[1000000] = 4
    np.testing.assert_array_equal(section.B(), [1, 2, 3])


@pytest.mark.parametrize("active", [True, False])
def test_clearing_resizable_length_source(active):
    def enabled(option):
        return option._parent.MODE() == 1

    section = cd.InputParametersDefinition.definition_from_dict({"ENERGY": [
        V("MODE", 1),
        V("N1", Length("A", "B", resizable=True), condition=enabled),
        V("N2", Length("A", "C", resizable=True), condition=enabled),
        *(V(name, int, is_repeated="NUMBERED", item_default=fill,
            is_optional=True, condition=enabled)
          for name, fill in (("A", 1), ("B", 2), ("C", 3))),
    ]}).create_object().ENERGY
    with ConfigurationTransaction(section):
        section.N1 = 2
        section.N2 = 2
    section.MODE = int(active)
    sources = [section[name] for name in ("A", "B", "C")]
    with pytest.raises(RuntimeError, match="abort"):
        with ConfigurationTransaction(section):
            sources[0].clear()
            assert not any(source.is_set() for source in sources)
            raise RuntimeError("abort")
    for fill, source in enumerate(sources, 1):
        assert_equal(source(), [fill, fill])

    sources[0].clear()
    assert not any(source.is_set() for source in sources)
    section.MODE = 1
    with pytest.warns(LengthMismatchWarning, match="Lengths differ: A=1, C=None"):
        section.B[0] = 3
    assert_equal(section.A(), [1])
    section.B = None
    assert not any(source.is_set() for source in sources)


def test_length_coordinates_only_matching_activity():
    section = cd.InputParametersDefinition.definition_from_dict({"ENERGY": [
        V("MODE", 1),
        V("N", Length("A", "B", "C", resizable=True, type=gt.Integer(min=0, max=4)),
          condition=lambda option: option._parent.MODE() >= 0),
        V("A", int, is_repeated="NUMBERED", item_default=1, is_optional=True),
        V("B", int, is_repeated="NUMBERED",
          item_default=lambda option: option._parent.A()[-1],
          is_optional=True, condition=Equal("ENERGY.MODE", 1)),
        V("C", gt.Array(int), item_default=3, is_optional=True,
          condition=Equal("ENERGY.MODE", 1)),
    ]}).create_object().ENERGY
    a, b, c = section.A, section.B, section.C
    a[0] = 10
    a[2] = 42
    with pytest.raises(DataValidityError, match="Invalid resize length"):
        a[1000000] = 99
    assert_equal(a(), [10, 1, 42])
    assert_equal(b(), [10, 42, 42])
    assert_equal(c(), [3, 3, 3])

    section.MODE = 0
    a[3] = 3
    assert section.N() == 4
    section.N = 1
    assert_equal(a(), [10])
    assert_equal(b(), [10, 42, 42])
    assert_equal(c(), [3, 3, 3])

    # The length now coordinates the inactive sources, not A.
    section.MODE = -1
    b.clear_inactive()
    assert_equal(a(), [10])
    assert not b.is_set() and not c.is_set()


def test_numbered_if():
    def make_definition(value_type):
        return cd.InputParametersDefinition.definition_from_dict({"ENERGY": [
            V("MODE", 0),
            V("KA", value_type, is_repeated=V.Repeated.NUMBERED_IF(
                lambda option: option._parent["MODE"]() == 1)),
        ]})

    definition = make_definition(int)

    for text, expected, written in (
        ("ENERGY MODE=0 KA1=4", [4], "ENERGY MODE=0 KA=4"),
        ("ENERGY KA=4 MODE=1", [4], "ENERGY MODE=1 KA1=4"),
        ("ENERGY MODE=1 KA1=4 KA2=5", [4, 5], "ENERGY MODE=1 KA1=4 KA2=5"),
    ):
        parameters = definition.read_from_string(text)
        assert np.array_equal(parameters.ENERGY.KA(), expected)
        assert compact(parameters.to_string()) == written

    with pytest.warns(DataValidityError, match="can contain only one value"):
        unnumbered = definition.read_from_string("ENERGY KA1=4 KA2=5 MODE=0")
    assert np.array_equal(unnumbered.ENERGY.KA(), [4, 5])
    with pytest.raises(DataValidityError, match="can contain only one value"):
        unnumbered.to_string(validate=False)

    with pytest.raises(DataValidityError, match="can contain only one value"):
        parameters.ENERGY.MODE = 0
    assert compact(parameters.to_string()) == "ENERGY MODE=1 KA1=4 KA2=5"

    parameters = definition.create_object()
    with pytest.raises(DataValidityError, match="can contain only one value"):
        parameters.ENERGY.KA = [7, 8]
    assert parameters.ENERGY.KA() is None

    with pytest.raises(pp.ParseBaseException):
        definition.read_from_string("ENERGY MODE=0 KA=4 KA1=5")

    vector_definition = make_definition(gt.SetOf(int, length=3))
    vector = vector_definition.read_from_string("ENERGY MODE=0 KA={1,2,3}")
    vector.ENERGY.MODE = 1
    assert compact(vector.to_string()) == "ENERGY MODE=1 KA1={1,2,3}"
    vector.ENERGY.KA.set(DangerousValue([[1, 2, 3], DangerousValue("bad")], validate=False))
    assert all(isinstance(item, DangerousValue) for item in vector.ENERGY.KA(unpack=False)())
    text = vector.to_string()
    assert compact(text) == "ENERGY MODE=1 KA1={1,2,3} KA2=bad"
    parsed = vector_definition.read_from_string(text, allow_dangerous=True)
    assert parsed.ENERGY.KA.is_dangerous()
    copied = parsed.copy(copy_values=True)
    assert copied.ENERGY.KA.is_dangerous() and copied.to_string() == text
    parsed.ENERGY.KA.set(copied.ENERGY.KA(unpack=False))
    parsed.ENERGY.KA[1] = [4, 5, 6]
    assert not parsed.ENERGY.KA.is_dangerous()
    assert_equal(parsed.ENERGY.KA(), [[1, 2, 3], [4, 5, 6]])
    with pytest.raises(IndexError):
        parsed.ENERGY.KA[np.array([[True, False, True], [False, True, False]])] = [1, 2, 3]
    with pytest.warns(DataValidityError, match="at least 3"):
        parsed.ENERGY.KA.set([[1, 2, 3], [7]], retain_invalid="typed", report_invalid="warn")
    assert parsed.ENERGY.KA.is_dangerous()
    assert_equal(parsed.ENERGY.KA()[1], [7])
    vector.ENERGY.KA.set(DangerousValue([[1, 2, 3]], gt.SetOf(int, length=3, format="{:03d}"), False))
    assert compact(vector.to_string()) == "ENERGY MODE=1 KA1={001,002,003}"


def test_sparse_stage_uses_public_index_rules():
    option = cd.InputParametersDefinition.definition_from_dict(
        {"ENERGY": [V("VALUE", 7, is_repeated="DICT")]}).create_object().ENERGY.VALUE
    assert option(all_values=True) is None and option[1] == 7
    with ConfigurationTransaction(option) as transaction:
        for index in (0, -1, 1.0, "1", "def"):
            with pytest.raises(KeyError):
                option.stage(transaction, 1, key=index)
            with pytest.raises(KeyError):
                option[index]
            with pytest.raises(KeyError):
                option.set({index: 1})
        option.stage(transaction, 4, key=[1, 3])
        option.stage(transaction, [5, 6], key=slice(2, 4))
    assert option(all_values=True) == {1: 4, 2: 5, 3: 6}


def test_sparse_numbered():
    definition = cd.InputParametersDefinition.definition_from_dict({"ENERGY": [
        V("GRID", gt.SetOf(int, length=1), fixed_value=3),
        V("NE", gt.SetOf(int, min_length=1)), V("Ime", 0.0),
    ]})
    for mode, valid, expected, invalid in (
        (V.Repeated.NO, "Ime=0.5", 0.5, ("Ime=0.5 Ime=2.0",)),
        (V.Repeated.DICT, "Ime1=0.4 Ime5=0.8", {1: 0.4, 5: 0.8},
         ("Ime=0.5", "Ime=0.5 Ime1=0.4 Ime5=0.8")),
        (V.Repeated.DEFAULTDICT, "Ime1=0.4 Ime5=0.8", {1: 0.4, 5: 0.8}, ("Ime=0.5 Ime=2.0",)),
    ):
        definition["ENERGY"]["Ime"].is_repeated = mode
        with generate_grammar():
            grammar = definition._grammar_of_values()
        assert_parse("ENERGY NE=1 " + valid, {"ENERGY": {"NE": as_array(1), "Ime": expected}}, grammar)
        for text in invalid:
            assert_not_valid("ENERGY NE=1 " + text, grammar)
    unset = definition.create_object().ENERGY.Ime
    assert unset() == unset.default_value and "def" not in unset and 2 not in unset
    parameters = definition.read_from_string("ENERGY NE=1 Ime=0.5 Ime1=0.4 Ime5=0.8")
    assert_equal(parameters.ENERGY.NE(), as_array(1))
    assert parameters.ENERGY.Ime() == 0.5
    assert parameters.ENERGY.Ime[5] == 0.8
    assert_equal(parameters.ENERGY.Ime[:], [0.4, 0.5, 0.5, 0.5, 0.8])
    assert parameters.ENERGY.Ime.as_dict() == parameters.ENERGY.Ime(all_values=True) == {"def": 0.5, 1: 0.4, 5: 0.8}

    parameters.ENERGY.Ime[1] = 0.7
    parameters.ENERGY.Ime[9] = 0.9
    assert compact(parameters.ENERGY.to_string()) == (
        "ENERGY GRID={3} NE={1} Ime=0.5 Ime1=0.7 Ime5=0.8 Ime9=0.9"
    )

    parameters.ENERGY.Ime[[1, 4, 9]] = 0.3
    assert_equal(parameters.ENERGY.Ime[[1, 5, 9]], [0.3, 0.8, 0.3])
    option = parameters.ENERGY.Ime
    parameters.ENERGY.Ime = {3: 5.0, "def": 3.0}
    assert_equal(option[:], [3.0, 3.0, 5.0])
    assert "def" in option and 3 in option and 2 not in option
    option[3] = None
    assert "def" in option and 3 not in option
    option[3] = 5.0
    for key, value, expected in ((slice(2, 5), [2.0, 3.0, 8.0], [3.0, 2.0, 3.0, 8.0]),
                                 (slice(1, 3), 7.0, [7.0, 7.0, 3.0, 8.0])):
        option[key] = value
        assert_equal(option[:], expected)

    parameters.ENERGY.Ime = {"def": 0.5, 1: 0.4, 5: 0.8}
    for index, expected, written in (
        (None, {"def": "uu", 1: 0.4, 5: 0.8}, "Ime=uu Ime1=0.4 Ime5=0.8"),
        (5, {"def": 1.0, 1: 0.4, 5: "uu"}, "Ime=1.0 Ime1=0.4 Ime5=uu"),
    ):
        option = parameters.ENERGY.Ime
        if index is not None:
            option.set(1.0)
        with pytest.raises(DataValidityError):
            if index is None:
                option.set("ss")
            else:
                option[index] = "ss"
        option.set_dangerous("uu", index=index)
        assert option.is_dangerous() and option(all_values=True) == expected
        assert option() == expected["def"]
        assert option.get(all_values=True, allow_dangerous=False) is None
        assert option(allow_dangerous=False) == (None if index is None else expected["def"])
        out = parameters.ENERGY.to_string()
        assert compact(out) == "ENERGY GRID={3} NE={1} " + written
        with pytest.raises(pp.ParseBaseException):
            definition.read_from_string(out)
        parameters = definition.read_from_string(out, allow_dangerous=True)
        assert parameters.ENERGY.Ime(all_values=True) == expected


def test_switch_shared_alias_and_assignment_priority():
    from ...common.configuration_definitions import switch

    def default(option):
        source = option._parent["SINGLE"]
        return source() if source.is_set() else None

    definition = cd.InputParametersDefinition("variant", [
        cd.InputSectionDefinition("TASK", [*switch("ENERGY.NE", {
            1: V("X", int, structural_name="SINGLE", is_optional=True),
            5: V("X", int, structural_name="ARRAY", is_repeated="NUMBERED",
                 default_value=default),
            3: [],
        })]),
        cd.InputSectionDefinition("ENERGY", [V("NE", 1)]),
    ], assignment_priority=("ENERGY", "NE"))
    p = definition.create_object()
    p.ENERGY.NE = 5
    assert p.TASK.X() is None
    p.set(X=1, NE=1)
    p.ENERGY.NE = 5
    p.TASK.X1 = 2
    assert_equal(p.TASK.X(), [1, 2])
    assert p.TASK.X is p.TASK["ARRAY"]
    assert list(p.get_members("X")) == [p.TASK.X]
    inactive = p.get_member("SINGLE")
    assert inactive is p.TASK["SINGLE"]
    assert (inactive.name, inactive.structural_name) == ("X", "SINGLE")
    assert inactive._get_path() == inactive._definition.get_path() == "TASK.SINGLE"
    stored = p.TASK.as_dict("explicit")
    assert stored["SINGLE"] == 1
    assert_equal(stored["ARRAY"], [1, 2])

    for expected, values in (
        (3, {"X": [3], "NE": 5}),
        (4, {"TASK.X": [4], "ENERGY.NE": 5}),
        (5, {"TASK": {"X": [5]}, "ENERGY": {"NE": 5}}),
    ):
        p.ENERGY.NE = 1
        p.set(values)
        assert_equal(p.TASK["X"](), [expected])
    with pytest.raises(DataValidityError):
        p.set(X=[3, 4], NE=1)
    assert p.ENERGY.NE() == 5
    with pytest.warns(DataValidityWarning, match=r"TASK\.SINGLE is inactive"):
        assert_equal(definition.read_from_string(p.to_string()).TASK.X(), [5])
    p.ENERGY.NE = 3
    with pytest.raises(KeyError):
        p.get_member("X")
    p.ENERGY.NE = 1
    assert p.TASK.X() == 1

def test_switch_equivalence_transfers_only_on_branch_change():
    task = cd.InputParametersDefinition.definition_from_dict({"TASK": [
        V("MODE", 0),
        *switch("MODE", {0: V("SINGLE", int, is_optional=True),
                         1: V("MANY", gt.Integer(min=1), is_optional=True, is_repeated="NUMBERED")},
                equivalence=[("SINGLE", "MANY")])
    ]}).create_object().TASK
    changes = []
    task["MANY"].add_hook(changes.append)
    task.SINGLE = 2
    assert not changes
    task["MANY"].add_hook(None)
    with ConfigurationTransaction(task):
        task.MODE = 1
        task.MODE = 0
    assert not task["MANY"].is_set()
    task.MODE = 1
    assert_equal(task.MANY(), [2])
    assert not task["SINGLE"].is_set()
    task.MANY = [3, 5]
    task.MODE = 0
    assert task.SINGLE() == 3
    task.SINGLE = 6
    assert not task["MANY"].is_set()
    task.MODE = 1
    assert_equal(task.MANY(), [6])
    for clear in (task["MANY"].clear, task.clear_inactive):
        task.MANY = [6, 8]
        task.MODE = 0
        assert_equal(task["MANY"](), [6, 8])
        clear()
        assert task.SINGLE() == 6 and not task["MANY"].is_set()
        task.MODE = 1
    task.MODE = 0
    with ConfigurationTransaction(task):
        task.SINGLE = -1
        task.MODE = 1
    assert not task.MANY.is_set()
    assert task["SINGLE"]() == -1
    task.validate("set")
    for why in ("setup", "save"):
        with pytest.warns(DataValidityWarning, match="is inactive and will not be saved"):
            task.validate(why)
    task.MANY = [7, 8]
    assert not task["SINGLE"].is_set()
    task.validate("save")


def test_switch_equivalence_validates_complete_transfer_and_rolls_back():
    def validate_target(option, why):
        if option.is_set() and (option._parent["A"].is_set() or option() == 3):
            return DataValidityError("Invalid transferred value")

    def validate_guard(option, why):
        if option() and option._parent["B"].is_set():
            return DataValidityError("Transfer forbidden by guard")

    task = cd.InputParametersDefinition.definition_from_dict({"TASK": [
        V("MODE", 0), V("GUARD", 0, validators=validate_guard),
        *switch("MODE", {0: V("A", int, is_optional=True),
                         1: V("B", int, is_optional=True, validators=validate_target)},
                equivalence=[("A", "B")]),
    ]}).create_object().TASK
    task.A = 3
    task.MODE = 1
    assert not task.B.is_set() and task["A"]() == 3

    task.MODE = 0
    task.A = 2
    with pytest.raises(DataValidityError, match="Transfer forbidden by guard"):
        with ConfigurationTransaction(task):
            task.MODE = 1
            task.GUARD = 1
    assert task.MODE() == 0 and task.GUARD() == 0
    assert task.A() == 2 and not task["B"].is_set()

    task.MODE = 1
    assert task.B() == 2 and not task["A"].is_set()


def test_switch_equivalence_skips_inactive_ancestor():
    ip = cd.InputParametersDefinition([
        cd.InputSectionDefinition("CONTROL", [V("MODE", 0), V("ENABLED", 1)]),
        cd.InputSectionDefinition("OUTER", [
            cd.InputSectionDefinition("INNER", [
                *switch("CONTROL.MODE", {
                    0: V("A", int, is_optional=True),
                    1: V("B", int, is_optional=True),
                }, equivalence=[("A", "B")]),
            ]),
        ], condition=Equal("CONTROL.ENABLED", 1)),
    ]).create_object()
    inner = ip["OUTER"]["INNER"]
    inner.A = 7
    ip.CONTROL.set(MODE=1, ENABLED=0)
    assert inner["A"]() == 7 and not inner["B"].is_set()
    ip.CONTROL.MODE = 0
    ip.CONTROL.ENABLED = 1
    ip.CONTROL.MODE = 1
    assert inner.B() == 7 and not inner["A"].is_set()


def test_switch_equivalence_copies_repeated_values():
    task = cd.InputParametersDefinition.definition_from_dict({"TASK": [
        V("MODE", 0),
        *switch("MODE", {0: V("A", int, is_optional=True, is_repeated="NUMBERED"),
                         1: V("B", int, is_optional=True, is_repeated="NUMBERED", repeated_count=2)},
                equivalence=[("A", "B")]),
    ]}).create_object().TASK
    task.set(A=[2, 3], MODE=1)
    assert_equal(task.B(), [2, 3])
    assert not task["A"].is_set()
    task.set(MODE=0, A=[2, 4, 6])
    assert_equal(task.A(), [2, 4, 6])
    assert not task["B"].is_set()
    task.MODE = 1
    assert not task.B.is_set()
    assert_equal(task["A"](), [2, 4, 6])


@pytest.mark.parametrize("resizable", [False, True])
def test_switch_equivalence_respects_lengths(resizable):
    reject_growth = resizable

    def validate_peer(option, why):
        if reject_growth and option.is_set():
            return DataValidityError("Cannot create C automatically")

    task = cd.InputParametersDefinition.definition_from_dict({"TASK": [
        V("MODE", 0),
        *switch("MODE", {
            0: V("A", int, is_optional=True),
            1: [V("B", gt.Integer(min=1), is_optional=True, is_repeated="NUMBERED"),
                V("C", int, is_optional=True, is_repeated="NUMBERED", item_default=7,
                  validators=validate_peer),
                V("N", Length("B", "C", resizable=resizable))],
        }, equivalence=[("A", "B")]),
    ]}).create_object().TASK
    task.A = 2
    if resizable:
        task.MODE = 1
        assert task.MODE() == 1 and task["A"]() == 2
        assert not task.B.is_set() and not task.C.is_set()
        task.MODE = 0
        reject_growth = False
    else:
        task["C"].set([7])
    task.MODE = 1
    assert_equal(task.B(), [2])
    assert_equal(task.C(), [7])
    task.MODE = 0
    task["C"].set([3, 4])
    with pytest.warns(DataValidityWarning, match="Lengths"):
        task.MODE = 1
    assert task.MODE() == 1 and not task.B.is_set() and task["A"]() == 2
    assert_equal(task.C(), [3, 4])
    with pytest.warns(DataValidityWarning, match=r"TASK\.A is inactive"), pytest.raises(DataValidityError, match="Lengths"):
        task.validate("save")


def test_switch_expression_selector():
    selector = And(Equal("ENERGY.NE", 5), Equal("CONTROL.ENABLED", 1))
    definition = cd.InputParametersDefinition.definition_from_dict({
        "TASK": [*switch(selector, {
            False: V("A", int, is_optional=True),
            True: V("B", int, is_optional=True),
        })],
        "ENERGY": [V("NE", 1)],
        "CONTROL": [V("ENABLED", 1)],
    })
    ip = definition.create_object()
    ip.ENERGY.NE = 5
    assert ip.TASK.B.is_allowed() and not ip.TASK["A"].is_allowed()
    ip.CONTROL.ENABLED = 0
    assert ip.TASK.A.is_allowed() and not ip.TASK["B"].is_allowed()
    with pytest.raises(ValueError, match="unordered"):
        cd.InputParametersDefinition("ordered", [
            cd.InputSectionDefinition("TASK", [
                *switch(selector, {True: V("X", int)})
            ], force_order=True),
        ]).create_object()
