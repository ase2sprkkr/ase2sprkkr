import numpy as np
import pyparsing as pp
import pytest

from ...common import grammar_types as gt
from ...common.repetition import Repeated
from ...common.warnings import DataValidityError, DataValidityWarning
from ...common.configuration_definitions import switch
from ...input_parameters import input_parameters_definitions as cd


V = cd.InputValueDefinition


class S(cd.InputSectionDefinition):
    custom_class = None


class IP(cd.InputParametersDefinition):
    custom_class = None


class TestRepeatedCountParsing:
    @pytest.mark.parametrize("repeated,keys", [
        (Repeated.LIST_SECTION, (None, None, None)),
        (Repeated.DICT_SECTION, (2, 4, 6)),
    ])
    def test_copy_retains_empty_occurrences(self, repeated, keys):
        definition = IP([S("ITEM", members=[
            V("VAL", int, 42), V("VECTOR", gt.Array(int, length=2), [1, 2]),
            V("OPTIONAL", float, is_optional=True),
        ], is_repeated=repeated)])
        source = definition.create_object()
        if repeated == Repeated.LIST_SECTION:
            assert 0 not in source.ITEM
        item = source.ITEM.add(keys[0])
        if repeated == Repeated.LIST_SECTION:
            assert 0 in source.ITEM and -1 in source.ITEM
            assert 1 not in source.ITEM and -2 not in source.ITEM
        item.VAL.set_default(2)
        for key in keys[1:]:
            source.ITEM.add(key)
        indices = range(len(keys)) if keys[0] is None else keys
        source.ITEM[indices[1]].set(VAL=10, VECTOR=[3, 4], OPTIONAL=1.5)
        np.testing.assert_equal(source.ITEM.values_of("VAL"), [2, 10, 42])
        np.testing.assert_equal(source.ITEM.values_of("VECTOR"), [[1, 2], [3, 4], [1, 2]])
        np.testing.assert_equal(source.ITEM.values_of("OPTIONAL"), [np.nan, 1.5, np.nan])

        copied = source.copy()
        assert list(copied.ITEM) == list(indices)
        np.testing.assert_equal(copied.ITEM.values_of("VAL"), [2, 10, 42])
        defaulted = copied.ITEM[indices[0]].VAL
        assert defaulted.default_value == 2 and not defaulted.is_set()
        item.VAL.set_default(None)
        cleared = source.copy().ITEM[indices[0]].VAL
        assert cleared.default_value is None and cleared() is None and not cleared.is_set()
        item.VAL.clear_default()
        assert source.copy().ITEM[indices[0]].VAL() == 42
        assert defaulted() == 2 and cleared() is None
        assert copied.ITEM.get_member(f"{indices[0]}.VAL")() == 2

    @pytest.mark.parametrize(("count", "parent_values", "values"), [
        ("single", {"N": 3}, (1,)),
        (None, {"N": 2}, (10, 20, 30)),
        (2, {"N": 2}, (10, 20)),
        ("N", {"N": 1}, (10,)),
        ("N", {"N": 3}, (1, 2, 3)),
        (lambda N, M: int(N) + int(M), {"N": 2, "M": 1}, (10, 20, 30)),
    ], ids=("single", "unbounded", "fixed", "one", "dependency", "sum"))
    def test_repeated_count(self, count, parent_values, values):
        kwargs = {} if count == "single" else {"is_repeated": Repeated.REPEATED, "repeated_with_name": True,
                                                "is_optional": count is None}
        if count not in (None, "single"):
            kwargs["repeated_count"] = count
        item = S("ITEM", members=[V("VAL", int, name_in_grammar=False)], **kwargs)
        parent = S("PARENT", members=[*(V(name, int) for name in parent_values), item])
        root = IP([parent])

        def input_data(rows):
            return ("PARENT\n"
                    + "".join(f"\t{name}={value}\n" for name, value in parent_values.items())
                    + "".join(f"\tITEM\n\t\t{value}\n" for value in rows))

        def check():
            parsed = root.read_from_string(input_data(values)).PARENT.ITEM
            actual = [parsed.VAL()] if count == "single" else [row.VAL() for row in parsed.values()]
            assert actual == list(values)

        if count is not None:
            invalid = [(*values, 99)]
            if count != "single":
                invalid.append(values[:-1])
            for rows in invalid:
                if count == "single" or not rows:
                    with pytest.raises(pp.ParseBaseException):
                        parent.parse(input_data(rows))
                else:
                    with pytest.raises(DataValidityError):
                        root.read_from_string(input_data(rows), report_invalid="raise")
        check()

    def test_repeated_count_dependency_from_parent_section(self):
        item = S("ITEM", members=[V("VAL", int, name_in_grammar=False)],
                 is_repeated=Repeated.REPEATED, repeated_count="..N", repeated_with_name=True)
        child = S("CHILD", members=[V("N", int), item])
        parent = S("PARENT", members=[V("N", int), child])
        root = IP([parent])

        source = ("PARENT\n\tN=2\n\tCHILD\n\t\tN=4\n"
                  "\t\tITEM\n\t\t\t10\n\t\tITEM\n\t\t\t20\n")
        parsed = root.read_from_string(source)

        assert child.get_member("N") is child["N"]
        assert child.get_member("..N") is parent["N"]
        assert parsed.PARENT.CHILD.get_member("N") is parsed.PARENT.CHILD["N"]
        assert parsed.PARENT.CHILD.get_member("..N") is parsed.PARENT["N"]
        assert parsed.PARENT.CHILD.ITEM.get_member("..N") is parsed.PARENT.CHILD["N"]
        assert parsed.PARENT.CHILD.ITEM.get_member("....N") is parsed.PARENT["N"]
        assert parsed.PARENT.CHILD.ITEM[0].get_member("..N") is parsed.PARENT.CHILD["N"]
        assert [instance["VAL"]() for instance in parsed.PARENT.CHILD.ITEM.values()] == [10, 20]

        duplicate = root.copy()
        root.clear_grammar_cache()
        for schema in (duplicate, root):
            assert [row.VAL() for row in schema.read_from_string(source).PARENT.CHILD.ITEM.values()] == [10, 20]

@pytest.mark.parametrize("ordered,second_incomplete", [
    (False, False), (False, True), (True, True),
])
def test_parallel_switch_and_repeated_counts_are_independent(ordered, second_incomplete, without_pyparsing_memoization):
    from concurrent.futures import ThreadPoolExecutor
    from threading import Barrier, local

    item = S("ITEM", members=[V("VAL", int, name_in_grammar=False)],
             is_repeated=Repeated.REPEATED, repeated_count="N",
             repeated_with_name=True)
    root = IP([S("PARENT", members=[
        V("N", int), *switch("N", {1: V("B", int), 3: V("C", int)}), item,
    ], force_order=ordered)])
    root.create_object()
    barrier = Barrier(2)
    seen = local()

    def overlap(grammar):
        def wait_once(_s, _loc, tokens):
            if not getattr(seen, "waited", False):
                seen.waited = True
                barrier.wait(timeout=5)
            return tokens
        grammar.add_parse_action(wait_once)

    root["PARENT"]["N"].add_grammar_hook(overlap)

    def parse(n, name, incomplete):
        data = f"PARENT\n\tN={n} {name}={n * 10}\n" + "\tITEM\n\t\t10\n" * n
        parent = root.read_from_string(data, allow_incomplete=incomplete).PARENT
        return len(parent.ITEM), parent[name](), parent["C" if name == "B" else "B"].is_allowed()

    with ThreadPoolExecutor(max_workers=2) as workers:
        first = workers.submit(parse, 1, "B", False)
        second = workers.submit(parse, 3, "C", second_incomplete)
        assert first.result(timeout=15) == (1, 10, False)
        assert second.result(timeout=15) == (3, 30, False)


def test_parse_source_section_without_dependent_target():
    source = S("SOURCE", members=[V("N", int)])
    item = S("ITEM", members=[V("VAL", int, name_in_grammar=False)],
             is_repeated=Repeated.REPEATED, repeated_count="..SOURCE.N",
             repeated_with_name=True)
    root = IP([source, S("CHILD", members=[item])])
    root.create_object()
    assert source.parse("SOURCE N=2").to_dict() == {"N": 2}


@pytest.mark.parametrize("repeated, initial, index", [
    (Repeated.NUMBERED, [10, 20], 1),
    (Repeated.DICT, {12: 20}, 12),
    (Repeated.DEFAULTDICT, {"def": 20}, 1),
    (Repeated.NUMBERED_IF(lambda _: False), [20], 0),
])
def test_numbered_attribute_access(repeated, initial, index):
    section = IP([S("ITEM", members=[
        V("A", int, is_repeated=repeated, is_optional=True),
    ])]).create_object().ITEM
    section.A = initial
    name = f"A{index}"
    assert getattr(section, name) == section.A[index] == 20
    setattr(section, name, 42)
    assert section.A[index] == 42


def test_numbered_attribute_lookup_precedence():
    section = IP([S("ITEM", members=[
        V("A", int, is_repeated=Repeated.NUMBERED, is_optional=True),
        V("A1", int, 7),
        V("A2", int, 8, is_hidden=True),
        V("B", int, is_repeated=Repeated.ARRAY, is_optional=True),
    ])]).create_object().ITEM
    section.A = [10, 20, 30]
    section.A1 = 9
    assert section.A1() == 9
    for name in ("A2", "B1"):
        with pytest.raises(AttributeError):
            getattr(section, name)
        with pytest.raises(AttributeError):
            setattr(section, name, 99)
    np.testing.assert_equal(section.A(), [10, 20, 30])


@pytest.mark.parametrize("repeated, keys", [
    (Repeated.LIST_SECTION, (None, None)),
    (Repeated.DICT_SECTION, (2, "Fe")),
])
def test_repeated_member_paths(repeated, keys):
    root = IP([S("ITEM", members=[
        V("VAL", int, is_optional=True),
        V("KA", int, is_repeated=True, is_optional=True),
        S("INNER", members=[V("N", int, is_optional=True)],
          is_repeated=Repeated.LIST_SECTION),
    ], is_repeated=repeated),
        S("AFTER", members=[V("OTHER", int, is_optional=True)]),
    ]).create_object()
    assert root.get_member("OTHER") is root.AFTER.OTHER
    rows = []
    for index, key in enumerate(keys):
        row = root.ITEM.add(key)
        rows.append(row)
        key = index if key is None else key
        path = f"ITEM[{key}]"
        assert root.get_member(path) is row
        assert row.VAL.get_path() == path + ".VAL"
        assert root.get_member(row.VAL.get_path(), is_option=True) is row.VAL
        assert list(root.get_members(path, is_option=True)) == []
        assert list(root.get_members(path, accept=lambda _: False)) == []
        assert root.ITEM.get_member(f"[{key}].VAL") is row.VAL
        assert root.get_member(f"ITEM.{key}.VAL") is row.VAL

        inner = row.INNER.add()
        assert inner.N.get_path() == path + ".INNER[0].N"
        assert root.get_member(inner.N.get_path()) is inner.N
        for invalid in (path + ".KA[0]", path + ".VAL[0]", path + ".VAL[0].N",
                        path + ".", path + ".INNER[0]."):
            with pytest.raises(KeyError):
                root.get_member(invalid)
        with pytest.raises(DataValidityError) as error:
            row.VAL.set("invalid")
        assert error.value.paths == ((path, "VAL"),)

    assert list(root.get_members("val", is_option=True)) == [row.VAL for row in rows]
    assert root.get_member("OTHER") is root.AFTER.OTHER
    for invalid in ("MISSING", "ITEM[", "ITEM[0]VAL", "ITEM[[]]"):
        with pytest.raises(KeyError):
            root.get_member(invalid)


@pytest.mark.parametrize("count,repeated,second", [
    ("N", Repeated.NUMBERED, 2),
    (2, Repeated.DICT, 100),
    ("N", Repeated.DICT, 100),
])
def test_interleaved_numbered_count(count, repeated, second):
    definition = IP([S("ITEM", members=[
        V("N", int),
        V("A", int, is_repeated=repeated, repeated_count=count),
        V("B", int),
    ])])
    text = f"ITEM\n\tA1=10 B=20 A{second}=30 N=2\n"
    section = definition.read_from_string(text).ITEM
    expected = [10, 30] if repeated == Repeated.NUMBERED else {1: 10, 100: 30}
    np.testing.assert_equal(section.A(all_values=True), expected)
    for invalid in (
        text.replace("A1=10", "A0=10"),
        text.replace(f"A{second}=30", "A1=30"),
    ):
        with pytest.raises(pp.ParseBaseException):
            definition.parse(invalid)
    with pytest.raises(DataValidityError):
        definition.read_from_string(text.rstrip() + " A3=40\n", report_invalid="raise")
    with pytest.warns(DataValidityError):
        incomplete = definition.read_from_string(text.replace(f"A{second}=30", ""))
    with pytest.raises(DataValidityError):
        incomplete.validate("save")
    if count == "N":
        with pytest.warns(DataValidityWarning):
            section.N = 3
        section.N = 2
    if repeated == Repeated.NUMBERED:
        with pytest.raises(pp.ParseBaseException):
            definition.parse(text.replace("A2=30", "A3=30"))


def test_custom_repeated_delimiter_requires_one_block():
    definition = IP([S("ITEM", members=[
        V("A", int, is_repeated=Repeated.NUMBERED, repeated_delimiter=";"),
        V("B", int),
    ])])
    text = "ITEM\n\tA1=10; A2=20 B=30\n"
    section = definition.read_from_string(text).ITEM
    np.testing.assert_equal(section.A(), [10, 20])
    with pytest.raises(pp.ParseBaseException):
        definition.parse("ITEM\n\tA1=10 B=30 A2=20\n")


def test_repeated_block_before_dependent_member():
    definition = IP([S("ITEM", members=[
        V("A", int, is_repeated=Repeated.NUMBERED, repeated_count="N"),
        V("B", int, name_in_grammar=False),
        V("N", int),
    ])])
    text = "ITEM\n\tA1=10 A2=20 30 N=2\n"
    parameters = definition.read_from_string(text, report_invalid="raise")
    section = parameters.ITEM
    np.testing.assert_equal(section.A(), [10, 20])
    assert section.B() == 30
    assert section.N() == 2
    restored = definition.read_from_string(parameters.to_string(validate=True), report_invalid="raise")
    np.testing.assert_equal(restored.to_dict(), parameters.to_dict())
    with pytest.raises(pp.ParseBaseException):
        definition.parse("ITEM\n\tA1=10 30 N=2 A2=20 40\n")
    with pytest.warns(DataValidityError):
        invalid = definition.read_from_string(text.replace("N=2", "N=3"))
    with pytest.raises(DataValidityError):
        invalid.validate("save")
