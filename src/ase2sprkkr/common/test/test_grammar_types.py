import datetime
import pickle
import warnings

import numpy as np
import pyparsing
import pytest
import unyt

from .. import grammar_types as gt
from ..grammar import generate_grammar


@pytest.mark.parametrize("transform,value,expected", [
    ("upper", "  iterating\t", "ITERATING"),
    ("lower", "  ITERATING\t", "iterating"),
    (None, "  Iterating\t", "Iterating"),
])
def test_keyword_trim_before_case_conversion(transform, value, expected):
    keyword = gt.Keyword(expected, "ALTERNATIVE", transform=transform, trim=True)
    for restored in (keyword, pickle.loads(pickle.dumps(keyword))):
        converted = restored.convert(value)
        assert converted == expected
        assert restored.validate(converted)
        assert restored.parse("'" + value + "'") == expected
    untrimmed = gt.Keyword(expected, transform=transform)
    with pytest.raises(ValueError):
        untrimmed.validate(untrimmed.convert(value))


def test_keyword_trim_before_alias_lookup():
    keyword = gt.Keyword("ITERATING", aliases={"ITR": "ITERATING"}, trim=True)
    assert keyword.convert("  itr\t") == keyword.parse("'  itr\t'") == "ITERATING"
    with pytest.raises(ValueError):
        keyword.validate(keyword.convert("  UNKNOWN  "))


def _assert_equal(actual, expected, message=None):
    np.testing.assert_equal(actual, expected, err_msg=message or "")


class TestGrammar:
    def test_is_the_same_value(self):
        assert gt.Integer.is_the_same_value(1, 1)
        assert not gt.Integer.is_the_same_value(1, 0)
        assert gt.Array.is_the_same_value(np.array([1, 2, 3]), np.array([1, 2, 3]))
        assert not gt.Array.is_the_same_value(np.array([1, 2, 3]), np.array([1, 2, 4]))
        assert gt.Array.is_the_same_value([1, 2, 3], [1, 2, 3])
        assert not gt.Array.is_the_same_value([1, 2, 3], [1, 2, 4])
        range_type = gt.Range(float)
        assert range_type.is_the_same_value(np.array([45., 45.]), np.array([45., 45.]))
        assert not range_type.is_the_same_value(np.array([45., 45.]), np.array([0., 0.]))

    def test_types(self):
        with generate_grammar():
            self._test_types()

    def _test_types(self):
        Error = object()
        ParseError = object()
        grammar_type = None
        cached_grammar = None

        def test(val, res):
            nonlocal grammar_type, cached_grammar
            # Creating a pyparsing grammar is much more expensive than
            # checking one more input value. Each type instance is used
            # for a series of cases without modifying its definition.
            if grammar_type is not type:
                cached_grammar = type.grammar()
                grammar_type = type
            if res is Error or res is ParseError:
                with pytest.raises((ValueError, pyparsing.ParseException)):
                    cached_grammar.parse_string(str(val), True)
                if res is Error:
                    test_invalid(val)
                else:
                    assert type.validate(val)
                return
            out, = cached_grammar.parse_string(str(val), True)
            _assert_equal(out, res, f"{val!r} for {type.__class__.__name__}")
            assert type.validate(out)

        def test_invalid(val):
            with pytest.raises(ValueError), warnings.catch_warnings():
                warnings.simplefilter("ignore")
                type.validate(type.convert(val))

        def test_warning(val, res):
            with warnings.catch_warnings(record=True) as warning_list:
                converted = type.convert(val)
                _assert_equal(converted, res)
                assert type.validate(converted)
            assert warning_list

        def test_valid(val):
            converted = type.convert(val)
            assert type.validate(converted) is True

        type = gt.QString()
        for val, res in [("1", "1"), ('"aaa bbb"', "aaa bbb"), ("aaa bbb", ParseError)]:
            test(val, res)

        type = gt.Integer()
        for val, res in [
            ("1", 1),
            ("a", Error),
            (1.1, Error),
            ("1.1 a", Error),
            ("-1", -1),
        ]:
            test(val, res)
        test_invalid((1, 2, 3))
        test_warning(1.0, 1)

        type = gt.Integer(min=-5, max=15)
        for val, res in [
            ("15", 15),
            (16, Error),
            (-6, Error),
            ("-5", -5),
        ]:
            test(val, res)

        type = gt.Real()
        for val, res in [("1", 1.0), ("a", Error), ("-1.1", -1.1), ("1.1 a", Error), ("-1e-2", -1e-2), ("-1D-2", -1e-2)]:
            test(val, res)
        test_invalid((1, 2, 3))

        type = gt.Real(min=-5.0, max=10.0)
        for val, res in [
            ("10", 10.0),
            ("10.0001", Error),
            ("-5.1", Error),
            ("-5", -5.0),
        ]:
            test(val, res)
        test_warning(1, 1.0)

        type = gt.String()
        for val, res in [("a", "a"), ("a a", Error), ("1", "1")]:
            test(val, res)
        for v in [1, 15.0, (1, 2, 3), ""]:
            test_invalid(v)

        type = gt.Energy()
        for val, res in [("1", 1.0 * unyt.Ry), ("Ry", Error), ("1 Ry", 1.0 * unyt.Ry), ("1 eV", 1.0 * unyt.eV)]:
            test(val, res)
        for v in ["aaaa", (1, 2, 3)]:
            test_invalid(v)
        test_warning(1, 1.0 * unyt.Ry)
        assert type.convert([2.0, str(unyt.eV)]) == 2.0 * unyt.eV

        type = gt.SetOf(int)
        for val, res in [("a{}", Error), ("{a}", Error), ("{1,2}", np.array([1, 2])), ("{1,a}", Error)]:
            test(val, res)
        for val, res in [("{1,2)", Error), ("{1,2", Error), ("(1,2)", np.array([1, 2])), ("[1,2]", np.array([1, 2]))]:
            test(val, res)
        for val, res in [("1,2)", Error), ("{1,2]", Error), ("[1,2]]", Error), ("1,2", np.array([1, 2]))]:
            test(val, res)

        for v in [[1.5, 2, 3], "asasd"]:
            test_invalid(v)
        test_warning([1.0, 2, 3], np.asarray([1, 2, 3]))
        for v in [[1, 2], np.array([1, 2, 3, 4])]:
            test_valid(v)

        type = gt.Array(int, min_length=3)
        for val, res in [
            ("a{} 3 4 4", Error),
            ("{a}", Error),
            ("1 2 3 4", np.array([1, 2, 3, 4])),
            ("1 2", Error),
            ("{1,a}", Error),
        ]:
            test(val, res)
        for v in [[1.5, 2, 3], "asasd", 3]:
            test_invalid(v)
        test_warning([1.0, 2, 3], np.asarray([1, 2, 3]))
        for v in [[1, 2, 3], np.array([1, 2, 3, 4])]:
            test_valid(v)

        type = gt.Array(int, min_length=3, as_list=True)
        parsed = type.parse("1 2 3 4")
        assert isinstance(parsed, list) and parsed == [1, 2, 3, 4]
        assert type.validate(parsed)

        type = gt.Sequence(int, str, float)
        for val, res in [("a{}", Error), ("{1 a 1.1}", Error), ("1 aaa 2.", (1, "aaa", 2.0))]:
            test(val, res)

        dtype = [("X", int), ("YY", object), ("ZZZ", float)]
        header = "X YY ZZZ"
        rows = "1 dog 2.5\n3 cat 3e-2"
        expected = np.array([(1, "dog", 2.5), (3, "cat", 3e-2)], dtype=dtype)
        type = gt.Table(X=int, YY=str, ZZZ=float)
        test(header + "\n" + rows, expected)
        assert not np.shares_memory(type.copy_value(expected), expected)
        test("XX YY ZZZ\n" + rows, Error)
        test(header + "\n" + rows.replace("1 dog", "1.1 dog"), Error)

        type = gt.Table(X=int, YY=str, ZZZ=float, repeat_sparse=["ZZZ"])
        test(header + "\n1 dog 2.5\n      3e-2\n2 cat 2.5\n      0.8",
             np.array([(1, "dog", 2.5), (1, "dog", 3e-2),
                       (2, "cat", 2.5), (2, "cat", 0.8)], dtype=dtype))
        type = gt.Table(X=int, YY=str, ZZZ=float, numbering=True)
        test(header + "\n1 1 dog 2.5\n2 3 cat 3e-2", expected)

        groups = [expected, np.array([(1, "dog", 2.5)], dtype=dtype),
                  np.array([(5, "dog", 55.5), (6, "cat", 3e-2)], dtype=dtype)]
        def grouped(groups, numbering, size=None):
            lines = [header]
            if size is not None:
                lines.append(f"GSIZE {size}")
            for group_index, group in enumerate(groups, 1):
                for row_index, (x, yy, zzz) in enumerate(group, 1):
                    prefix = f"{group_index} " if numbering else ""
                    lines.append(f"{prefix}{row_index} {x} {yy} {zzz}")
            return "\n".join(lines)

        type = gt.Table(X=int, YY=str, ZZZ=float, numbering=True, grouping=True)
        text = grouped(groups, True)
        test(text, groups)
        converted = type.convert(groups)
        assert isinstance(converted, list)
        _assert_equal(converted, groups)
        test(text.replace("\n3 ", "\n4 "), Error)
        test(text.replace("\n3 1 ", "\n3 2 ").replace("\n3 2 6 ", "\n3 3 6 "), Error)

        groups[1] = np.array([(1, "dog", 2.5), (1, "hat", 2.5)], dtype=dtype)
        for numbering, groups_as_list in ((True, False), (False, False), (False, True)):
            type = gt.Table(X=int, YY=str, ZZZ=float, numbering=numbering,
                            grouping=True, group_size="GSIZE", groups_as_list=groups_as_list)
            text = grouped(groups, numbering, 2)
            test(text, groups if groups_as_list else np.array(groups))
            if not groups_as_list:
                test(text.replace("GSIZE 2", "GSIZE 3"), Error)
                test(grouped([groups[0], groups[1][:1], groups[2]], numbering, 2), Error)

        for flatten in (False, True):
            type = gt.Table(X=int, numbering="Y", flatten=flatten)
            expected = np.array([1, 3]) if flatten else np.array([[1], [3]])
            test("Y X\n1 1\n2 3", expected)
            _assert_equal(type.convert(expected), expected)
        type = gt.Table({"X": int, "Y": gt.String(default_value="")}, default_values=True)
        test("X Y\n1", type.assemble([(1, "")]))
        type = gt.Table({"X": gt.Array(int, length=2), "Y": int})
        converted = type.convert([([1], 2)])
        np.testing.assert_equal(converted["X"][0], [1])
        with pytest.raises(ValueError):
            type.validate(converted)

        for type in (gt.PotMixed.I, gt.Mixed.I):
            for val, res in [
                ("1", 1), ("-2", -2), ("-2.4", -2.4), ("Fe", "Fe"),
                ("{1,2,3}", np.array([1, 2, 3])),
                ("{1.,2.,3.}", np.array([1.0, 2.0, 3.0])),
            ]:
                test(val, res)
            if type is gt.PotMixed.I:
                for val, res in [("T", True), ("F", False), ("Fe Co", "Fe Co")]:
                    test(val, res)
            else:
                test("", True)
                test("aaaa aaaa", ParseError)
                for v in ["asdasdsad", 8.0]:
                    test_valid(v)
                for values in ([2, 3], [2.0, 3.0]):
                    converted = type.convert(values)
                    _assert_equal(converted, np.array(values))
                    assert type.validate(converted)

        type = gt.Table(X=int, YY=str, ZZZ=float, numbering=True, format=">20", numbering_format="<4")
        data = """ X YY ZZZ
        1 2 dog 2.5"""
        parsed = type.parse(data)
        data2 = type.string(parsed)
        assert len(data2) == 2 * (4 + 3 * 21 + 1) - 1

        type = gt.Range(float)
        for val, res in [("{40,50}", np.array([40.0, 50.0])), ("40", 40.0), ("{40,50,60}", Error), ("{40}", Error)]:
            test(val, res)
        for v in [[1.0, 2, 3], "asasd"]:
            test_invalid(v)
        array = lambda *args: np.asarray(args)  # noqa: E731
        for v, r in [(3, 3.0), ((5, 1.0), array(5.0, 1.0)), ((7.0, 3), array(7.0, 3.0))]:
            test_warning(v, r)
        for v in [[1.0, 3.0], 8.0]:
            test_valid(v)

        type = gt.Date()
        for val, res in [("{40,50}", Error), ("23.01.2020", datetime.date(2020, 1, 23)), ("40", Error)]:
            test(val, res)


def test_bracketed_string_sets_in_input_mixed():
    """Unknown input values may have string arrays without consuming scalars."""
    grammar = gt.mixed.grammar()
    for opener, closer in (("{", "}"), ("[", "]"), ("(", ")")):
        result = grammar.parse_string(f"{opener}Fe,Co{closer}", parse_all=True)
        _assert_equal(result[0], np.array(["Fe", "Co"]))

    for invalid in ("Fe,Co", "{ }", "{}", "[ ]", "( )"):
        try:
            parsed = grammar.parse_string(invalid, parse_all=True)[0]
        except pyparsing.ParseBaseException:
            continue
        if invalid == "Fe,Co":
            assert not isinstance(parsed, np.ndarray)
        else:
            assert not (isinstance(parsed, np.ndarray) and len(parsed) == 0)


def test_mixed_string_sets_can_be_assigned_and_pickled():
    for grammar_type in (gt.mixed, gt.Variant()):
        value = grammar_type.convert(["Fe", "Co"])
        _assert_equal(value, np.array(["Fe", "Co"]))
        assert grammar_type.validate(value)
        assert pickle.loads(pickle.dumps(grammar_type)).validate(value)
        reparsed = grammar_type.grammar().parse_string(grammar_type.string(value), parse_all=True)[0]
        _assert_equal(reparsed, value)


def test_grammar_type_dispatch_for_strings_and_restricted_sequences():
    assert gt.type_from_value("Fe") is gt.String.I
    assert gt.type_from_value("Fe Co") is gt.QString.I
    assert gt.type_from_value("Fe,Co") is gt.QString.I

    short, pair = gt.SetOf(int, length=1), gt.SetOf(int, length=2)
    restricted = gt.CustomMixed((gt.Integer.I, short, pair))
    assert restricted.convert(2) == 2
    converted = restricted.convert([2, 3])
    assert restricted.get_type(converted) is pair
    np.testing.assert_array_equal(converted, [2, 3])
    assert gt.Array(int).convert([2**40])[0] == 2**40
    vector = gt.Array(int, length=2, after_convert=lambda _, value: value.astype(np.uint64))
    with pytest.raises(ValueError, match="cannot be stored"):
        gt.Array(vector).convert([[-1, 2]])
    with pytest.raises(pyparsing.ParseBaseException):
        gt.Array(int).parse(str(2**100))
    with pytest.raises(ValueError):
        restricted.convert(["Fe", "Co"])


@pytest.mark.parametrize("kwargs,expected_type", [
    ({}, tuple),
    ({"as_list": True}, list),
    ({"names": ("number", "symbol")}, tuple),
])
def test_sequence_conversion_matches_parsing(kwargs, expected_type):
    grammar_type = gt.Sequence(int, str, **kwargs)
    parsed = grammar_type.grammar().parse_string("2 Fe", parse_all=True)[0]
    assert isinstance(parsed, expected_type)
    assert tuple(parsed) == (2, "Fe")

    for value in ([2, "Fe"], (2, "Fe")):
        converted = grammar_type.convert(value)
        assert type(converted) is type(parsed)
        assert converted == parsed
        assert grammar_type.validate(converted)
    if "names" in kwargs:
        assert parsed.number == 2
        assert parsed.symbol == "Fe"


def _parse_numpy_array(grammar_type, text):
    with generate_grammar():
        return grammar_type.grammar().parse_string(text, parse_all=True)[0]


@pytest.mark.parametrize("dtype, expected", [(float, float), (int, int), (None, [])])
@pytest.mark.filterwarnings("error")
def test_numpy_array_empty_input(dtype, expected):
    value_type = gt.NumpyArray(dtype, lines=0, shape=(0, 2))
    values = _parse_numpy_array(value_type, "")
    assert values.shape == (0, 2)
    assert values.dtype == np.dtype(expected)


def test_numpy_array_blank_fixed_width_fields():
    values = _parse_numpy_array(gt.NumpyArray(float, delimiter=2, lines=1), "    ")
    np.testing.assert_array_equal(values, [np.nan, np.nan])


def test_numpy_array_trivial_parsing_preserves_values_and_shape():
    text = "1.0 2.0 3.0\n4.0 5.0 6.0\n"
    expected = _parse_numpy_array(gt.NumpyArray(float), text)
    actual = _parse_numpy_array(gt.NumpyArray(float, trivial_parsing=True), text)
    np.testing.assert_array_equal(actual, expected)
    assert actual.shape == (2, 3)

    for grammar_type in (gt.NumpyArray(float, trivial_parsing=True), gt.NumpyArray(trivial_parsing=float)):
        single_row = _parse_numpy_array(grammar_type, "1.0 2.0 3.0\n")
        np.testing.assert_array_equal(single_row, [1., 2., 3.])
    actual = _parse_numpy_array(gt.NumpyArray(float, shape=(-1, 2), trivial_parsing=True), "1 2\n3 4\n")
    np.testing.assert_array_equal(actual, [[1.0, 2.0], [3.0, 4.0]])


@pytest.mark.parametrize("trivial_parsing", (False, True))
def test_numpy_array_preserves_nonfinite_data(trivial_parsing):
    value_type = gt.NumpyArray(float, trivial_parsing=trivial_parsing)
    values = _parse_numpy_array(value_type, "nan inf -inf 0.0\n")
    np.testing.assert_array_equal(values, [np.nan, np.inf, -np.inf, 0.])
    assert value_type.validate(values)


def test_numpy_array_trivial_parsing_rejects_malformed_data():
    for text in ("1 2\n3\n", "1 2\n3 x\n"):
        with pytest.raises(ValueError):
            _parse_numpy_array(gt.NumpyArray(float, trivial_parsing=True), text)


def test_numpy_array_trivial_parsing_requires_supported_configuration():
    with pytest.raises(ValueError, match="explicit.*dtype"):
        gt.NumpyArray(trivial_parsing=True)
    with pytest.raises(ValueError, match="whitespace-delimited"):
        gt.NumpyArray(float, delimiter=10, trivial_parsing=True)
    with pytest.raises(ValueError, match="exactly one numeric dtype"):
        gt.NumpyArray(dtypes=[float, int], trivial_parsing=True)

@pytest.mark.parametrize("attempt", range(8))
def test_grouped_table_can_be_parsed_concurrently(without_pyparsing_memoization, attempt):
    from concurrent.futures import ThreadPoolExecutor
    from threading import Barrier, local

    barrier = Barrier(2)
    seen = local()

    def row_condition(value):
        # Both parses have consumed their distinct group-size headers
        # when they reach the first row.
        if value[0] == 1 and not getattr(seen, "waited", False):
            seen.waited = True
            barrier.wait(timeout=5)
        return True

    with generate_grammar():
        table = gt.Table(X=int, grouping=True, group_size="GSIZE",
                         row_condition=row_condition)
        grammar = table.grammar()

    def parse(size):
        text = f"X\nGSIZE {size}\n" + "\n".join(
            f"{i} {i}" for i in range(1, size + 1)
        )
        return grammar.parse_string(text, parse_all=True)[0]

    with ThreadPoolExecutor(max_workers=2) as workers:
        first = workers.submit(parse, 2)
        second = workers.submit(parse, 3)
        assert first.result(timeout=15).shape[1] == 2
        assert second.result(timeout=15).shape[1] == 3

def test_unit_grammar_sharing_does_not_share_validators_or_default_units():
    from ..grammar import grammar_build

    units = {"eV": unyt.eV, "Ry": unyt.Ry}
    positive = gt.RealWithUnits(units=units, default_unit="eV",
                                condition=lambda v: bool(v.value > 0) or "positive required")
    negative = gt.RealWithUnits(units=units, default_unit="eV",
                                condition=lambda v: bool(v.value < 0) or "negative required")
    rydberg = gt.RealWithUnits(units=units, default_unit="Ry")

    # Compiling additional definitions cannot change an already compiled
    # grammar's validation or its default unit.
    with grammar_build():
        first = positive.grammar("FIRST")
    with grammar_build():
        second = negative.grammar("SECOND")
        third = rydberg.grammar("THIRD")

    assert first.parse_string("2")[0] == 2 * unyt.eV
    assert second.parse_string("-2")[0] == -2 * unyt.eV
    assert third.parse_string("2")[0].units == unyt.Ry
    with pytest.raises(pyparsing.ParseBaseException, match="positive required"):
        first.parse_string("-2")
    with pytest.raises(pyparsing.ParseBaseException, match="negative required"):
        second.parse_string("2")
    assert positive.parse("2") == 2 * unyt.eV


def test_standalone_type_full_parse_is_independent_of_active_builder():
    value_type = gt.Integer()
    assert value_type.parse("12\n") == 12
    with generate_grammar():
        assert value_type.parse("12\n") == 12
        assert value_type.parse("12 other", whole_string=False) == 12
        with pytest.raises(pyparsing.ParseBaseException):
            value_type.parse("12 other")


def test_numpy_array_separate_records():
    values = np.arange(14, dtype=float).reshape(2, 7)
    with generate_grammar():
        array = gt.NumpyArray(dtype=float, shape=(2, 7), items_per_line=5,
                           separate_rows=True, trivial_parsing=True)
        text = array.string(values)
        assert [len(line.split()) for line in text.splitlines()] == [5, 2, 5, 2]
        np.testing.assert_array_equal(array.parse(text), values)
        np.testing.assert_array_equal(array.parse(text.replace("e", "D")), values)


@pytest.mark.parametrize("dtype,value", [
    (float, "12.5"), (float, 1 + 2j),
    (np.float32, np.array([1.1], dtype=np.float64)),
    (np.int8, np.array([128], dtype=np.int64)),
])
def test_unrepresentable_array_value(dtype, value):
    with pytest.raises(ValueError, match="cannot be stored"):
        gt.NumpyArray(dtype).convert(value)


def test_safe_array_conversion():
    values = np.array([1, 2], dtype=np.int64)
    np.testing.assert_array_equal(gt.NumpyArray(np.int8).convert(values), values)
    values = np.array([1.1], dtype=np.float32)
    np.testing.assert_array_equal(gt.NumpyArray(np.float64).convert(values), values)


def test_canonical_numpy_arrays_are_reused():
    values = np.arange(6, dtype=int)
    item = gt.Integer(after_convert=lambda _, value: value + 1)
    assert gt.Array(int).convert(values) is values
    np.testing.assert_equal(gt.Array(item).convert(values), values + 1)
    class IncrementedInteger(gt.Integer):
        def _convert(self, value):
            return super()._convert(value) + 1

    np.testing.assert_array_equal(gt.Array(IncrementedInteger()).convert(values), values + 1)
    vectors = values.reshape(3, 2)
    assert gt.Array(gt.Array(int, length=2)).convert(vectors) is vectors
    np.testing.assert_equal(gt.Array(gt.Array(item, length=2)).convert(vectors), vectors + 1)
    homogeneous = gt.Table({"X": int, "Y": int})
    assert homogeneous.convert(vectors) is vectors
    assert homogeneous.zero_data(0).shape == (0, 2)
    assert isinstance(homogeneous.numpy_type, np.dtype)
    table = gt.Table({"X": item, "Y": int})
    expected = vectors.copy()
    expected[:, 0] += 1
    np.testing.assert_equal(table.convert(vectors), expected)
    empty = table.convert(np.empty((0, 2), dtype=np.int16))
    assert empty.shape == (0, 2)
    assert table.validate(empty)


def test_table_uses_occurrence_dtype():
    class ObjectInteger(gt.Integer):
        def numpy_dtype(self):
            return object, ()

    table = gt.Table({"X": ObjectInteger(), "Y": int})
    values = table.convert([(2, 3)])
    assert isinstance(table.numpy_type, np.dtype) and values.dtype == table.numpy_type
    assert values.dtype["X"] == np.dtype(object)
    assert table.zero_data(0).shape == (0,) and table.zero_data(0).dtype == values.dtype
    table.validate(values)


def test_table_representation_uses_numpy_dtype():
    row = (datetime.date(2026, 12, 7), "Fe")
    for named_result in (None, False, True):
        table = gt.Table({"DATE": gt.Date(), "LABEL": str}, named_result=named_result)
        values = table.convert([row])
        assert values.shape == ((1,) if named_result else (1, 2))
        assert values.dtype.names == (("DATE", "LABEL") if named_result else None)
        assert tuple(values[0]) == row
        assert table.validate(values)


@pytest.mark.parametrize("value_type", [gt.Real(), gt.Real(min=0), gt.Energy(), gt.SetOf(float, length=2)])
def test_nan_rejected_by_default(value_type):
    value = [1., np.nan] if isinstance(value_type, gt.SetOf) else np.nan
    with pytest.raises(ValueError, match="NaN is not allowed"):
        value_type.validate(value_type.convert(value))


@pytest.mark.parametrize("value_type, value, text", [
    (gt.Real(nan="NaN"), np.inf, "1e999"),
    (gt.Energy(), -np.inf, "-1e999 Ry"),
    (gt.SetOf(float, length=2), [1., np.inf], "{1,1e999}"),
    (gt.Complex(), complex(1., -np.inf), "1 -1e999"),
])
def test_infinity_rejected(value_type, value, text):
    with pytest.raises(ValueError, match="Infinity is not allowed"):
        value_type.validate(value_type.convert(value))
    with pytest.raises(pyparsing.ParseBaseException):
        value_type.parse(text)


@pytest.mark.parametrize("value_type, text, expected", [
    (gt.Real(allow_inf=True), "+Inf", np.inf),
    (gt.Energy(allow_inf=True), "-Infinity Ry", -np.inf),
    (gt.Complex(allow_inf=True), "1 -INF", complex(1., -np.inf)),
])
def test_infinity_allowed(value_type, text, expected):
    value_type = pickle.loads(pickle.dumps(value_type))
    value = value_type.parse(text)
    assert value == value_type.convert(expected)
    assert value_type.validate(value)
    with pytest.raises(ValueError, match="NaN is not allowed"):
        value_type.validate(value_type.convert(np.nan))


@pytest.mark.parametrize("value, canonical", [(np.float32(1.25), float), (np.complex64(1.25+2j), complex)])
def test_single_precision_numeric_conversion(value, canonical):
    value_type = gt.type_from_type(type(value))
    assert value_type is gt.type_from_type(canonical)
    assert value_type.validate(value)
    converted = value_type.convert(value)
    assert type(converted) is canonical and converted == value
    assert value_type.parse(value_type.string(converted)) == converted


def test_energy_bounds_use_default_units():
    value_type = gt.Energy(min=1, max=2)
    assert value_type.validate(1.5 * unyt.Ry)
    assert value_type.validate((1.5 * unyt.Ry).to("eV"))
    for value in (2., 30.):
        with pytest.raises(ValueError):
            value_type.validate(value * unyt.eV)


def test_explicit_nan_syntax():
    value_type = gt.Real(nan="NaN")
    assert np.isnan(value_type.parse("NaN"))
    assert value_type.validate(float("nan")) is True


def test_structural_and_validation_length():
    for bound in ("min_length", "max_length"):
        with pytest.raises(ValueError):
            gt.Array(int, length=3, **{bound: 3})
    bounded = gt.SetOf(int, min_length=1, max_length=1)
    assert bounded.numpy_dtype() == (object, ())
    assert gt.SetOf(int, length=1).numpy_dtype() == (int, (1,))
    np.testing.assert_equal(bounded.grammar("ITEM", defer_validation=True).parse_string("{1,2}", True)[0], [1, 2])
    with pytest.raises(pyparsing.ParseException):
        bounded.grammar("ITEM").parse_string("{1,2}", True)
    assert gt.SetOf(int, length=1).adapt([4, 5]) == [4, 5]
    source = np.array([4, 5])
    bounded.adapt(source)[0] = 9
    np.testing.assert_equal(source, [4, 5])
    for fixed, text in (
        (gt.SetOf(int, length=1), "{1,2}"),
        (gt.Array(int, length=2, write_length=True), "1 4"),
        (gt.SetOf(gt.QString(), length=2, require_brackets=True), "{a}"),
    ):
        with pytest.raises(pyparsing.ParseException):
            fixed.grammar(defer_validation=True).parse_string(text, parse_all=True)


@pytest.mark.parametrize("value_type", [gt.Real(gt=0, lt=2), gt.Energy(gt=0, lt=2), gt.Integer(gt=0, lt=2)])
def test_exclusive_numeric_bounds(value_type):
    value_type.validate(value_type.convert(1. if isinstance(value_type, gt.Real) else 1))
    for value in (0, 2):
        with pytest.raises(ValueError, match="strictly"):
            value_type.validate(value_type.convert(float(value) if isinstance(value_type, gt.Real) else value))
        with pytest.raises(pyparsing.ParseException):
            value_type.parse(str(value))
