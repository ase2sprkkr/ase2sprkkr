import pytest

from ...common.repetition import Repeated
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
        definition = IP([S("ITEM", members=[V("VAL", int, 42)], is_repeated=repeated)])
        source = definition.create_object()
        if repeated == Repeated.LIST_SECTION:
            assert 0 not in source.ITEM
        item = source.ITEM.add(keys[0])
        if repeated == Repeated.LIST_SECTION:
            assert 0 in source.ITEM and -1 in source.ITEM
            assert 1 not in source.ITEM and -2 not in source.ITEM
        empty = source.copy()
        assert len(empty.ITEM) == 1
        assert next(iter(empty.ITEM.values())).VAL() == 42
        item.VAL.set_default(2)
        for key in keys[1:]:
            source.ITEM.add(key)
        indices = range(len(keys)) if keys[0] is None else keys
        source.ITEM[indices[1]].VAL = 10

        copied = source.copy()
        assert list(copied.ITEM) == list(indices)
        assert [item.VAL() for item in copied.ITEM.values()] == [2, 10, 42]
        defaulted = copied.ITEM[indices[0]].VAL
        assert defaulted.default_value == 2 and not defaulted.is_set()
        item.VAL.set_default(None)
        cleared = source.copy().ITEM[indices[0]].VAL
        assert cleared.default_value is None and cleared() is None and not cleared.is_set()
        item.VAL.clear_default()
        assert source.copy().ITEM[indices[0]].VAL() == 42
        assert defaulted() == 2 and cleared() is None
        for index in indices:
            assert copied.ITEM.get_member(index) is copied.ITEM[index]
            assert copied.ITEM.get_member(f"{index}.VAL") is copied.ITEM[index]["VAL"]

    def test_container_callbacks_are_deferred_until_first_use(self):
        class CountingValue(V):
            def __init__(self, *args, **kwargs):
                self.added_count = 0
                super().__init__(*args, **kwargs)

            def added_to_container(self, container):
                self.added_count += 1
                super().added_to_container(container)

        value = CountingValue("VALUE", int)
        section = S("SECTION", members=[value])

        assert value.container is None
        assert value.added_count == 0

        root = IP([section])
        assert value.container is section
        assert value.added_count == 1

        root.create_object()
        assert value.added_count == 1

    @pytest.mark.parametrize(("count", "parent_values", "values"), [
        ("single", {"N": 3}, (1,)),
        (None, {"N": 2}, (10, 20, 30)),
        (2, {"N": 2}, (10, 20)),
        ("N", {"N": 1}, (10,)),
        ("N", {"N": 3}, (1, 2, 3)),
        (lambda N: int(N) * 2, {"N": 2}, (1, 2, 3, 4)),
        (lambda N, M: int(N) + int(M), {"N": 2, "M": 1}, (10, 20, 30)),
    ], ids=("single", "unbounded", "fixed", "one", "dependency", "double", "sum"))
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

        def check(rows):
            parsed = root.read_from_string(input_data(rows))
            if count == "single":
                assert parsed.PARENT.ITEM.VAL() == rows[0]
            else:
                assert [it.VAL() for it in parsed.PARENT.ITEM.values()] == list(rows)

        check(values)
        if count is not None:
            for rows in (((*values, 99),) if count == "single" else (values[:-1], (*values, 99))):
                with pytest.raises(Exception):
                    parent.parse(input_data(rows))
            if count != "single" and len(values) > 1:
                with pytest.raises(Exception):
                    parent.parse(input_data(values * 2))
            check(values)

    def test_repeated_count_dependency_from_parent_section(self):
        item = S(
            "ITEM",
            members=[V("VAL", int, name_in_grammar=False)],
            is_repeated=Repeated.REPEATED,
            repeated_count="..N",
            repeated_with_name=True,
        )
        child = S("CHILD", members=[V("N", int), item])
        parent = S("PARENT", members=[V("N", int), child])
        root = IP([parent])

        parsed = root.read_from_string(
            "PARENT\n\tN=2\n\tCHILD\n"
            "\t\tN=4\n"
            "\t\tITEM\n\t\t\t10\n"
            "\t\tITEM\n\t\t\t20\n"
        )

        assert child.get_member("N") is child["N"]
        assert child.get_member("..N") is parent["N"]
        assert len(parent["N"].grammar_hooks) == 1
        assert child["N"].grammar_hooks == []
        assert parsed.PARENT.CHILD.get_member("N") is parsed.PARENT.CHILD["N"]
        assert parsed.PARENT.CHILD.get_member("..N") is parsed.PARENT["N"]
        assert parsed.PARENT.CHILD.ITEM.get_member("..N") is parsed.PARENT.CHILD["N"]
        assert parsed.PARENT.CHILD.ITEM.get_member("....N") is parsed.PARENT["N"]
        assert parsed.PARENT.CHILD.ITEM[0].get_member("..N") is parsed.PARENT.CHILD["N"]
        assert parsed.PARENT.CHILD.ITEM.get_member(0) is parsed.PARENT.CHILD.ITEM[0]
        assert parsed.PARENT.CHILD.ITEM.get_member("0.VAL") is parsed.PARENT.CHILD.ITEM[0]["VAL"]
        assert [instance["VAL"]() for instance in parsed.PARENT.CHILD.ITEM.values()] == [10, 20]

def test_parallel_repeated_counts_are_independent(without_pyparsing_memoization):
    from concurrent.futures import ThreadPoolExecutor
    from threading import Barrier, local

    item = S("ITEM", members=[V("VAL", int, name_in_grammar=False)],
             is_repeated=Repeated.REPEATED, repeated_count="N",
             repeated_with_name=True)
    root = IP([S("PARENT", members=[V("N", int), item])])
    root.create_object()
    barrier = Barrier(2)
    seen = local()

    def overlap(grammar):
        def wait_once(tokens):
            if not getattr(seen, "waited", False):
                seen.waited = True
                barrier.wait(timeout=5)
            return tokens
        grammar.add_parse_action(wait_once)

    root["PARENT"]["N"].add_grammar_hook(overlap)

    def parse(n):
        data = f"PARENT\n\tN={n}\n" + "\tITEM\n\t\t10\n" * n
        return len(root.read_from_string(data).PARENT.ITEM)

    with ThreadPoolExecutor(max_workers=2) as workers:
        first = workers.submit(parse, 1)
        second = workers.submit(parse, 3)
        assert first.result(timeout=15) == 1
        assert second.result(timeout=15) == 3


def test_parse_source_section_without_dependent_target():
    source = S("SOURCE", members=[V("N", int)])
    item = S("ITEM", members=[V("VAL", int, name_in_grammar=False)],
             is_repeated=Repeated.REPEATED, repeated_count="..SOURCE.N",
             repeated_with_name=True)
    root = IP([source, S("CHILD", members=[item])])
    root.create_object()
    assert source.parse("SOURCE N=2").to_dict() == {"N": 2}
