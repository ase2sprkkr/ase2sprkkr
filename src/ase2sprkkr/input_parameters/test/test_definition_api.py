"""Public definition API contracts."""

import numpy as np
import pytest

from ...common.configuration_expressions import Value, Equal, Greater, GreaterEqual, First, If, In, Contains, IsSet, NotSet, Not, NotIn
from ...common.configuration_definitions import switch
from ...common.generated_configuration_definitions import Length
from ...common.dangerous_values import DangerousValue
from ...common.grammar_types import Integer, Keyword, SetOf
from ...common.warnings import DataValidityError, DataValidityWarning
from ..input_parameters_definitions import (
    InputParametersDefinition, InputValueDefinition as V, InputSectionDefinition as Section,
)


def test_definition_callbacks_and_member_names():
    parameters = InputParametersDefinition("example", [
        Section("TASK", [V("NK", SetOf(int), [8])]),
        Section("ITEM", [
            V("root", int, lambda option: option._root.TASK.NK()[0]),
            V("parent", int, lambda option: option._parent.root()),
            V("ACTIVE", 1, condition=Greater(First("TASK.NK"), 1)),
            V("MODE", str, If(Equal(First("TASK.NK"), 8), "plane", "line")),
            V("POINTS", SetOf(int), Value("TASK.NK")),
        ]),
    ]).create_object()
    row = parameters.ITEM
    assert row.root() == row.parent() == 8
    assert row.ACTIVE.is_allowed() and row.MODE() == "plane"
    assert list(row.POINTS()) == [8]

    parameters.TASK.NK.set([1])
    assert row.root() == row.parent() == 1
    assert not row["ACTIVE"].is_allowed() and row.MODE() == "line"
    assert list(row.POINTS()) == [1]

    row.root = 5
    assert row.root() == row.parent() == 5


def test_lookup_and_first_fall_back_for_missing_empty_and_dangerous_values():
    p = InputParametersDefinition("example", [
        Section("TASK", [V("NK", SetOf(int), is_optional=True), V("ZERO", 0)])
    ]).create_object()
    assert p.get("TASK.ZERO", default=None) == 0
    assert p.get("TASK.NK", default=1) is None
    for path in ("TASK.MISSING", "MISSING.NK"):
        assert p.get(path, default=None) is None
        assert p.get(path, default=1) == 1
        with pytest.raises(KeyError):
            p.get(path)
    first = First("TASK.NK", fallback=9)
    explicit = First(Value("TASK.NK"), fallback=9)
    for value in (None, [], DangerousValue(4, validate=False),
                  DangerousValue([4, 5], validate=False)):
        p.TASK.NK.set(value)
        assert first(p) == explicit(p) == 9
    assert Value("TASK.NK")(p) is None
    assert Value("TASK.NK", allow_dangerous=True)(p) == [4, 5]
    assert First(Value("TASK.NK", allow_dangerous=True))(p) == 4
    assert Value("TASK.NK", default=False)(p) is None
    path = "TASK.MISSING"
    assert Value(path, default=False)(p) is False
    assert Value(path)(p) is None
    assert First(path, fallback=9)(p) == 9
    for path in ("TASK.NK", "TASK.MISSING"):
        assert not Equal(path, 4)(p)
        assert not Greater(path, 2)(p) and not GreaterEqual(2, path)(p)
    assert Equal("TASK.MISSING", None)(p)
    with pytest.raises(KeyError):
        Value("TASK.MISSING", default=...)(p)


def test_in_predicate():
    p = InputParametersDefinition("example", [
        Section("CONTROL", [V("TEST", int, is_optional=True)])
    ]).create_object()
    predicate = In("CONTROL.TEST", (2, 3))
    not_in = NotIn("CONTROL.TEST", (2, 3))
    negated = Not(predicate)
    assert not NotIn("CONTROL.MISSING", (2, 3))(p)
    assert not NotIn("CONTROL.TEST", None)(p)
    assert not In("CONTROL.MISSING", (None, 2))(p)
    assert not In("CONTROL.TEST", (None, 2))(p)
    for value, expected in ((None, False), (1, False), (2, True), (3, True),
                            (DangerousValue(2, validate=False), False)):
        p.CONTROL.TEST.set(value)
        assert predicate(p) is expected
        assert not_in(p) is (value == 1)
        assert negated(p) is (not expected)
    assert In(Value("CONTROL.TEST", allow_dangerous=True), {2, 3})(p)
    assert In(lambda _: 3, lambda _: (2, 3))(p)


def test_contains_predicate():
    p = InputParametersDefinition("example", [
        Section("TASK", [V("GRID", SetOf(Keyword("3", "5")), is_optional=True)])
    ]).create_object()
    predicate = Contains("TASK.GRID", "3")
    for value, expected in ((None, False), ([], False), (["5"], False),
                            (["5", "3"], True)):
        p.TASK.GRID.set(value)
        assert predicate(p) is expected
    assert not Contains("TASK.MISSING", "3")(p)


def test_presence_predicates():
    p = InputParametersDefinition("example", [
        Section("TASK", [V("N", int, 0), V("OPTIONAL", int, is_optional=True)])
    ]).create_object()

    def check(path, explicit, allow_dangerous, expected):
        kwargs = dict(explicit=explicit, allow_dangerous=allow_dangerous)
        assert (IsSet(path, **kwargs)(p), NotSet(path, **kwargs)(p)) == expected

    for explicit in (False, True):
        for allow_dangerous in (False, True):
            check("TASK.OPTIONAL", explicit, allow_dangerous, (False, True))
            for path in ("TASK.MISSING", "MISSING.N"):
                check(path, explicit, allow_dangerous, (False, False))
            for value, expected in (
                (None, (False, True) if explicit else (True, False)),
                (0, (True, False)),
                (DangerousValue(2, validate=False),
                 (True, False) if allow_dangerous else (False, False)),
            ):
                p.TASK.N.set(value)
                check("TASK.N", explicit, allow_dangerous, expected)
            p.TASK.N.set(None)

    p.TASK.OPTIONAL.result = DangerousValue(2, validate=False)
    check("TASK.OPTIONAL", False, False, (False, False))
    check("TASK.OPTIONAL", False, True, (True, False))
    check("TASK.OPTIONAL", True, False, (False, True))


def test_expression_descriptions():
    predicate = IsSet("ENERGY.EMIN", explicit=True)
    assert predicate.__doc__ == "ENERGY.EMIN is explicitly set"
    assert NotSet("ENERGY.EMIN", explicit=True).__doc__ == "ENERGY.EMIN is explicitly unset"
    assert Value("ENERGY.EMIN").__doc__ == "ENERGY.EMIN"
    assert If(predicate, None, -0.2).__doc__ == "-0.2 (unless ENERGY.EMIN is explicitly set)"
    assert If(predicate, None, None).__doc__ is None


def test_definition_default_assignment_converts_without_changing_presence():
    keyword = V("MODE", Keyword("A", "B"), is_required=True)
    array = V("POINTS", SetOf(int), [1])
    presence = keyword.is_required, keyword.is_optional
    keyword.default_value = "b"
    array.default_value = [2, 3]
    assert keyword.default_value == "B"
    assert isinstance(array.default_value, np.ndarray)
    assert array.default_value.tolist() == [2, 3]
    assert (keyword.is_required, keyword.is_optional) == presence
    keyword.default_value = lambda option: "a"
    assert callable(keyword.default_value)
    assert keyword.get_value() == "A"
    keyword.default_value = None
    assert keyword.default_value is None
    assert (keyword.is_required, keyword.is_optional) == presence


def test_definition_info_can_be_modified_and_copied():
    definition = V("N", 1, info="Original")
    definition.set_info("Updated")
    assert definition.info(generic=False) == "Updated"
    assert definition.copy().info(generic=False) == "Updated"
    definition.set_info(None)
    assert definition.info(generic=False) == ""


def test_default_is_converted_only_once():
    definition = V("N", Integer(after_convert=lambda _, value: value + 1), 0)
    definition.default_value = 10
    assert definition.get_value() == definition.copy().get_value() == 11

    definition = definition.copy(result_is_visible=True)
    option = definition.create_object()
    assert option.default_value == 11
    assert definition.copy().create_object().default_value == 11
    option.result = 20
    assert option.default_value == 21
    option.clear_result()
    assert option.default_value == 11
    definition.default_value = lambda option: 30
    assert option.default_value == 31


def test_fixed_value_assignment_during_definition_construction():
    definition = V("N", SetOf(int), [2], is_required=True)
    definition.fixed_value = 1
    option = definition.create_object()
    with pytest.raises(DataValidityError, match="is fixed"):
        option.set([2])
    with pytest.raises(DataValidityError, match="is fixed"):
        option[0] = 2
    assert option().tolist() == [1]
    editable = definition.copy(is_fixed=False).create_object()
    editable.set([2])
    assert editable().tolist() == [2]

    fixed = Equal("TASK.M", 7)
    p = InputParametersDefinition("example", [
        Section("TASK", [V("M", int, 5),
                         V("B", SetOf(int), [1, 2], is_fixed=fixed).copy(),
                         V("C", int, 1, is_repeated="NUMBERED", is_fixed=fixed)]),
    ]).create_object()
    p.TASK.set(B=[3, 4], C=[3, 4])
    p.TASK.M.set(7)
    q = p.copy(copy_values=True)
    for name in ("B", "C"):
        option = q.TASK[name]
        assert option.is_fixed()
        with pytest.raises(DataValidityError, match=f"TASK.{name} is fixed"):
            option[0] = 8
    assert q.TASK.B().tolist() == p.TASK.B().tolist() == [1, 2]
    np.testing.assert_equal(q.TASK.C(), [1, 1])
    np.testing.assert_equal(q.as_dict(True)["TASK"]["C"], [1, 1])
    np.testing.assert_equal(q.as_dict("explicit")["TASK"]["C"], [3, 4])
    q.TASK.M.set(5)
    assert not q.TASK.B.is_fixed()
    assert q.TASK.B().tolist() == [3, 4]
    assert q.TASK.C[0] == 3 and q.TASK.C[1] == 4
    q.validate("save")


@pytest.mark.parametrize("repeated", ("DICT", "DEFAULTDICT"))
def test_fixed_repeated_dictionary_of_arrays(repeated):
    schema = InputParametersDefinition("example", [
        Section("TASK", [V("A", SetOf(int), fixed_value=[1, 2],
                           is_repeated=repeated, is_always_added=False)]),
    ])
    p = schema.create_object()
    option = p.TASK.A
    assert not option.is_changed()
    values = {"def" if repeated == "DEFAULTDICT" else 1: [1, 2], 2: [1, 2]}
    option.set(values)
    with pytest.raises(DataValidityError, match="is fixed"):
        option.set({**values, 2: [1, 3]})
    assert option.is_changed()
    np.testing.assert_equal(option(all_values=True), values)
    parsed = schema.read_from_string(p.to_string(validate=True))
    np.testing.assert_equal(parsed.TASK.A(all_values=True), values)
    option[2] = DangerousValue(7, validate=False)
    np.testing.assert_equal(p.as_dict(True, copy=True)["TASK"]["A"], {**values, 2: 7})


@pytest.mark.parametrize("reverse", [False, True])
def test_bulk_fixed_assignment_warn_rejects_only_conflicting_values(reverse):
    def validate_presence(option, why):
        if option._parent.F.is_set():
            return DataValidityError("F must not be explicitly stored")

    p = InputParametersDefinition("example", [
        Section("TASK", [
            V("N", int, 5, validators=validate_presence),
            V("F", SetOf(int), fixed_value=[1, 2]),
            V("NF", Length("F")),
            V("G", int, fixed_value=Value("TASK.N")),
            V("C", int, 3, is_fixed=Equal("TASK.N", 7)),
            *switch("N", {5: V("A", int, is_optional=True),
                          7: V("B", int, is_optional=True)}, equivalence=[("A", "B")]),
        ]),
    ]).create_object()
    p.TASK.set(C=9, A=3)
    values = [("F", [4, 5]), ("G", 6), ("C", 4), ("N", 7)]
    if reverse:
        values.reverse()

    with pytest.warns(DataValidityError, match="is fixed") as warnings:
        p.TASK.set(dict(values), report_invalid="warn")
    assert len(warnings) == 3
    assert {w.message.paths for w in warnings} == {
        (("TASK", name),) for name in ("F", "G", "C")
    }
    assert p.TASK.N() == p.TASK.G() == 7
    assert p.TASK.F().tolist() == [1, 2] and not p.TASK.F.is_set()
    assert p.TASK.NF() == 2
    assert p.TASK.B() == 3 and not p.TASK["A"].is_set()
    assert not p.TASK.G.is_set()
    assert p.TASK.C() == 3
    p.TASK.N = 5
    assert p.TASK.C() == 9
