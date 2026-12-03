"""Grammar types for array, sequences and tables"""

from collections import namedtuple, abc
import numpy as np
import pyparsing as pp
import itertools
import copy
from typing import List, Optional, Union
from ..alternative_types import numpy_types

from ..grammar import generate_grammar, delimitedList, line_end, White, Forward
from .grammar_type import GrammarType, compare_numpy_values, type_from_type, type_from_default_value, TypedGrammarType
from ..decorators import add_to_signature, cached_property
from .basic import Integer, Real, Unsigned, QString, real


_named_sequence_types = {}


def _restore_named_sequence(names, values):
    return _named_sequence_type(names)(*values)


def _named_sequence_type(names):
    names = tuple(names)
    value_type = _named_sequence_types.get(names)
    if value_type is None:
        value_type = namedtuple("_".join(names), names)

        def _reduce(value):
            return _restore_named_sequence, (names, tuple(value))

        value_type.__reduce__ = _reduce
        _named_sequence_types[names] = value_type
    return value_type


def _array_dtype_condition_always_true(_type, _shape):
    return True


def _array_dtype_condition_not_object(value_type, _shape):
    return value_type is not object


def _array_dtype_condition_not_object_and_scalar(value_type, shape):
    return value_type is not object and not len(shape)


class Array(GrammarType):
    """A (numpy) array of values of one type"""

    delimiter = White(" \t").suppress()
    delimiter_str = " "
    array_access = True

    def __init__(
        self,
        type,
        default_value=None,
        length=None,
        max_length=None,
        min_length=None,
        write_length=False,
        as_list=False,
        format=None,
        delimiter=None,
        **kwargs,
    ):
        """
        Parameters
        ----------
        type
          The grammar type of the values in the list (it can be given by a python type)

        default_value
          The default value for the list

        length
          If it is set, the list have to have just this length (it sets ``min_`` and ``max_length`` to the ``length``)

        min_length
          The minimal allowed length of the list.

        max_length
          The maximal allowed length of the list.

        write_length
          Write length of the array as the first element.

        as_list
          Type of the value array. True means List, False means np.ndarray, or custom type (e.g. tuple)
          can be provided. However, the value can be set using tuple or list anyway.
        """
        if isinstance(type, (list, np.ndarray)):
            if default_value is not None:
                raise ValueError(
                    "It is not possible for an Array to provide default_value both in 'default_value' and in 'type' argument"
                )
            default_value = type
            type = type[0].__class__
        self.type = type_from_type(type)
        if format is not None:
            self.type = self.type.copy()
            self.type.format = format
        self.as_list = as_list
        super().__init__(default_value=default_value, **kwargs)
        self.min_length = min_length or length
        self.max_length = max_length or length
        self.write_length = write_length
        self._delimiter_spec = delimiter

        self._build_grammar()

    def _build_grammar(self):
        with generate_grammar():
            self._grammar = self._do_build_grammar()

    def _do_build_grammar(self):
        delimiter = self.delimiter

        if self._delimiter_spec is not None:
            self.delimiter_str = self._delimiter_spec
            delimiter = pp.Suppress(self._delimiter_spec)

        grammar = self.type.grammar()
        if self.write_length:
            grammar = pp.Word(pp.nums).set_parse_action(lambda t: int(t[0])) + pp.ZeroOrMore(delimiter + grammar)

            def check(s, loc, x):
                if len(x) != x[0] + 1:
                    raise pp.ParseException(s, loc, "Wrong number of list items")
                return x[1:]

            grammar.set_parse_action(check)
        elif self.min_length and self.min_length == self.max_length:
            if delimiter:
                g2 = delimiter + grammar
                grammar = grammar + g2 * (self.max_length - 1)
            else:
                grammar = grammar * self.max_length
        else:
            grammar = delimitedList(grammar, delimiter)

        self._set_convert_action(grammar)
        grammar.set_name(self.grammar_name())
        return grammar

    def __getstate__(self):
        state = self.__dict__.copy()
        state.pop("_grammar", None)
        return state

    def __setstate__(self, state):
        self.__dict__.update(state)
        self._build_grammar()

    def _set_convert_action(self, grammar):
        if self.as_list:
            if callable(self.as_list):
                grammar = grammar.add_parse_action(lambda x: self.as_list(x.asList()))
            else:
                grammar = grammar.add_parse_action(lambda x: [x.asList()])
        else:
            grammar.add_parse_action(lambda x: self.convert(x.asList()))

    def __str__(self):
        if self.min_length == self.max_length:
            if self.min_length:
                length = f" of length {self.min_length}"
            else:
                length = ""
        else:
            if self.min_length is not None:
                length = f"{self.min_length}<=n"
            else:
                length = "n"
            if self.max_length is not None:
                length += f"<={self.max_length}"
            length = f" with length {length}"
        return f"Array(of {self.type}{length})"

    def grammar_name(self):
        gn = self.type.grammar_name()
        if self.min_length is not None and self.min_length == self.max_length:
            return f"{self.min_length}*{gn}"
        return f"{gn}{self.delimiter_str}{gn}{self.delimiter_str}..."

    def _string(self, val):
        it = iter(val)
        if self.write_length:
            out = str(len(val))
        else:
            i = next(it)
            out = self.type.string(i)
        for i in it:
            out += self.delimiter_str
            out += self.type.string(i)
        return out

    def _validate(self, value, why="set"):
        if callable(self.as_list):
            cls = self.as_list
        elif self.as_list:
            cls = list
        else:
            cls = np.ndarray
        if not isinstance(value, cls):
            return f"A value of the {cls} type is required, a {value.__class__} is given"

        for i, v in enumerate(value):
            try:
                self.type.validate(v, why="set")
            except ValueError as e:
                raise ValueError("Value {} in the set is incorrect: {}".format(i, str(e))) from e
        if self.min_length is not None and len(value) < self.min_length:
            return f"The array should be at least {self.min_length} items long, it has {len(value)} items"
        if self.max_length is not None and len(value) > self.max_length:
            return f"The array can not have more than {self.max_length} items, it has {len(value)} items"
        return True

    @cached_property
    def _dtype_condition(self):

        if np.__version__ >= "1.23":
            return _array_dtype_condition_always_true
        if np.__version__ >= "1.20":
            return _array_dtype_condition_not_object
        else:
            return _array_dtype_condition_not_object_and_scalar

    def convert(self, value):
        if isinstance(value, abc.Mapping):
            raise ValueError(
                f"An array-like value is required, mapping "
                f"{type(value).__name__} is not allowed"
            )

        if self.as_list:
            if callable(self.as_list):
                value = value if isinstance(value, self.as_list) else self.as_list(value)
                return self.as_list(self.type.convert(item) for item in value)
            else:
                value = list(value) if isinstance(value, tuple) else value
                return [self.type.convert(item) for item in value]

        type, shape = self.type.numpy_dtype()
        type = numpy_types.get(type, type)

        if not isinstance(value, np.ndarray):
            if not hasattr(value, "__iter__"):
                value = [value]
                ln = 1
            else:
                ln = len(value)

            if self._dtype_condition(type, shape):

                value = (self.type.convert(i) for i in value)
                out = np.fromiter(value, dtype=(type, shape), count=ln)
            else:
                value = [self.type.convert(i) for i in value]
                out = np.asarray(value)
            return out
        elif type is not value.dtype and np.dtype(type) is not value.dtype:
            value = value.astype((type, shape))
        return value

    is_the_same_value = staticmethod(compare_numpy_values)

    @property
    def is_numpy_array(self):
        return not self.as_list

    def numpy_dtype(self):
        dtype, shape = self.type.numpy_dtype()
        if self.min_length and self.min_length == self.max_length:
            return dtype, (self.min_length,) + shape
        return object

    def additional_description(self, prefix):
        if self.type:
            return self.type.additional_description(prefix)


class SetOf(Array):
    """Set of values of the same type. E.g. {1,2,3}"""

    delimiter = pp.Suppress(pp.Literal(",") | pp.Literal(";") | White(" \t")).set_name("[,; ]")
    delimiter_str = ","

    @add_to_signature(Array.__init__)
    def __init__(self, type, *args, require_brackets=False, **kwargs):
        if 'prefix' in kwargs or 'postfix' in kwargs:
            raise ValueError("For a custom prefix/postfix use Array, not SetOf")
        self.require_brackets = require_brackets
        super().__init__(type, *args, **kwargs)

    def _suppress(x):
        return []

    with generate_grammar():
        _prefixes =  {
              '{': pp.Literal('{').set_parse_action(_suppress),
              '[': pp.Literal('[').set_parse_action(_suppress),
              '(': pp.Literal('(').set_parse_action(_suppress),
        }

        _postfixes =  {
              '{': pp.Literal('}').set_parse_action(_suppress),
              '[': pp.Literal(']').set_parse_action(_suppress),
              '(': pp.Literal(')').set_parse_action(_suppress),
        }

    def _do_build_grammar(self):
        if self.require_brackets and isinstance(self.type, QString):
            # QString's generic word grammar accepts '[' and '('; inside a
            # bracketed set these characters are structural delimiters.
            # Keep the restriction local to this SetOf rather than changing
            # scalar QString parsing throughout the application.
            item = pp.Word(pp.printables, exclude_chars='",;{}[]()') | pp.QuotedString('"')
            g = delimitedList(item, self.delimiter)
            self._set_convert_action(g)
        else:
            g = super()._do_build_grammar()
        out = []
        for i in ( '{', '[', '(' ):
            out.append(self._prefixes[i] + g + self._postfixes[i])
        if not self.require_brackets:
            out.append(g)
        out = pp.MatchFirst(out).set_name(
            f"bracketed {g}" if self.require_brackets
            else f"[{{([]]?{g}[}}])]?"
        )
        return out
        #out | self.type.grammar(param_name).copy().add_parse_action(lambda x: np.atleast_1d(x.asList()))

    def _string(self, val):
        return '{' + super()._string(val) + '}'

    def copy_value(self, value):
        return copy.deepcopy(value)


class Complex(TypedGrammarType):
    numpy_type = complex

    @add_to_signature(TypedGrammarType.__init__)
    def __init__(self, delimiter="", **kwargs):
        self.data = Array(Real.I, length=2, delimiter=delimiter, **kwargs)
        self._build_grammar()
        super().__init__()

    def _build_grammar(self):
        self._grammar = self.data.grammar().set_parse_action(self._parse_complex_tokens)

    def _parse_complex_tokens(self, tokens):
        return complex(*tokens[0])

    def __getstate__(self):
        state = self.__dict__.copy()
        state.pop("_grammar", None)
        return state

    def __setstate__(self, state):
        self.__dict__.update(state)
        self._build_grammar()

    def convert(self, value):
        return complex(value)

    def _validate(self, value, why="set"):
        return isinstance(value, (complex, np.complexfloating)) or "A complex value required, {value} given."

    def _grammar_name(self):
        return "{complex (as 2 reals)}"

    def _string(self, val):
        return real._string(val.real) + " " + real._string(val.imag)

    __str__ = GrammarType.__str__


class Sequence(GrammarType):
    """A sequence of values of given types"""

    array_access = True

    def __init__(
        self,
        *types,
        format="",
        format_all=False,
        allowed_values=None,
        default_values=False,
        names=None,
        as_list=False,
        **kwargs,
    ):
        super().__init__(**kwargs)
        self.names = (
            names if isinstance(names, dict)
            else {name: i for i, name in enumerate(names)} if names
            else None
        )
        self.as_list = as_list
        if isinstance(format, dict):
            format = {type_from_type(k): v for k, v in format.items()}
        if isinstance(format, (str, dict)):
            format = itertools.repeat(format)
        self.types = [type_from_default_value(i, dfs, format_all=format_all) for i, dfs in zip(types, format)]
        if allowed_values and not isinstance(allowed_values, set):
            allowed_values = set(allowed_values)
        self.allowed_values = allowed_values
        self.default_values = default_values

    @property
    def value_type(self):
        if self.names:
            return _named_sequence_type(self.names)
        return list if self.as_list else tuple

    def value_constructor(self, *values):
        if self.names:
            return self.value_type(*values)
        return list(values) if self.as_list else values

    def __len__(self):
        return len(self.types)

    def __bool__(self):
        return True

    def _grammar(self, param_name=False):
        def grm(type):
            g = type.grammar(param_name)
            if self.default_values and type.default_value is not None:
                g = g | pp.Empty().set_parse_action(lambda x: type.default_value)
            return g

        grammars = [grm(i) for i in self.types]
        grammar = pp.And(grammars).set_parse_action(lambda x: [self.value_constructor(*x)])
        if self.allowed_values is not None:
            grammar.add_condition_ex(
                lambda x: x[0] in self.allowed_values, lambda x: f"{x[0]} is not in the list of allowed values"
            )
        return grammar

    def _validate(self, value, why="set"):
        if not isinstance(value, (self.value_type)) or len(value) != len(self.types):
            return f"A tuple of {len(self.types)} values is required"
        for i, j in zip(self.types, value):
            i.validate(j, why=why)
        return True

    def convert(self, value):
        if not isinstance(value, self.value_type):
            return self.value_constructor(*value)
        return value

    def grammar_name(self):
        return " ".join((f"{j.grammar_name()}" for j in self.types))

    def _string(self, val):
        out = []
        for i, v in zip(self.types, val):
            out.append(" ")
            out.append(i.string(v))
        return "".join(out)

    def _option_index(self, key):
        if self.names and isinstance(key, str):
            return self.names[key]
        return key

    def get_option_index(self, option, key):
        return option()[self._option_index(key)]

    def set_option_index(self, option, key, value):
        values = list(option())
        values[self._option_index(key)] = value
        option.set(values)

    def option_attribute_index(self, name):
        if self.names:
            return self.names.get(name)
        return None

    is_the_same_value = staticmethod(compare_numpy_values)


class SpecialColumn:
    """A special column for :class:`Table`"""

    def __init__(self, table, column, label, format, *, default_format="<4"):
        if column.__class__ is str:
            label = column
            column = True
        column = Unsigned.I if column is True else column
        if column:
            if format and not (format is True and column.format):
                if format is True:
                    format = default_format
                column = column.copy()
                column.format = format
        self.column = column
        self.label = label
        self.format = format

    def __bool__(self):
        return bool(self.column)

    def add_grammar(self, grammar):
        return self.column.grammar() + grammar

    def add_header_grammar(self, grammar):
        if self.label:
            grammar = pp.CaselessKeyword(self.label) + grammar
        return grammar

    def format_string(self, val):
        if not self.column:
            return ""
        return self.column.format_string(val)

    def header(self):
        return self.format_string(self.label or "") + " "

    def __repr__(self):
        if not self.column:
            return "<No>"
        return f"<Special column{' ' if self.label else ''}{self.label} of type {self.column}>"


class Table(GrammarType):
    """Tabular values, optionally with named columns.

    For example, an SPR-KKR table may look like:

    .. code-block:: text

       IQ     IREFQ       IMQ       NOQ  ITOQ  CONC
        1         1         1         1     1 1.000
        2         2         2         1     2 1.000
    """

    array_access = True
    name_in_grammar = False

    def __init__(
        self,
        columns: List[GrammarType] = None,
        header: Optional[bool] = None,
        free_header=False,
        format={float: ">22.14", None: ">16"},
        format_all=True,
        numbering: Union[str, bool, GrammarType] = None,
        numbering_label=None,
        numbering_format=True,
        free_numbering: bool = False,
        grouping=False,
        grouping_label=None,
        grouping_format=True,
        prefix=None,
        postfix=None,
        length=None,
        row_condition=None,
        flatten=False,
        default_values=False,
        named_result=None,
        group_size=None,
        group_size_format="{:<12}{}",
        groups_as_list=None,
        repeat_sparse=None,
        fast_numeric=False,
        value_codes=None,
        **kwargs,
    ):
        """Configure the table grammar and its storage representation.

        Parameters
        ----------
        columns : sequence or mapping, optional
            Column grammar types. A mapping also supplies column names.
        header : bool, optional
            Whether the input has a header; inferred from column names by default.
        free_header : bool, optional
            Accept arbitrary text in the header rather than the declared names.
        format : mapping, optional
            Value formatting used for the individual columns.
        format_all : bool, optional
            Pass formatting options to all column grammar types.
        numbering : bool, str or GrammarType, optional
            Add a row-numbering column; a string supplies its heading.
        numbering_label : str, optional
            Explicit label for the numbering column.
        numbering_format : str or bool, optional
            Formatting of the numbering column.
        free_numbering : bool, optional
            Do not require consecutive row numbers in the input.
        grouping : bool or GrammarType, optional
            Represent the input as groups of rows, with group numbering.
        grouping_label : str, optional
            Label for the grouping column.
        grouping_format : str or bool, optional
            Formatting of group numbers.
        prefix, postfix : str, optional
            Text written before or after the table.
        length : int, optional
            Expected table length or number of groups.
        row_condition : callable, optional
            Condition to validate for each row.
        flatten : bool, optional
            Return a one-dimensional representation for suitable tables.
        default_values : bool, optional
            Permit column grammar defaults.
        named_result : bool, optional
            Use a NumPy structured array with named columns; detected if omitted.
        group_size : str, optional
            Header option specifying the required number of rows in each group.
        group_size_format : str, optional
            Format for the group-size header.
        groups_as_list : bool, optional
            Store groups in a list instead of a multidimensional array.
        repeat_sparse : object, optional
            Define how incomplete rows repeat values from preceding rows.
        fast_numeric : bool, optional
            Use the bulk regex/NumPy reader for regular numeric table rows.
            Unsupported table features are rejected rather than silently changed.
        value_codes : mapping, optional
            Map enumerated text tokens to numeric codes during bulk parsing;
            the original tokens are restored in the returned structured array.
        kwargs : mapping
            Column names and grammar types, when ``columns`` is omitted.
        """
        if columns is None:
            columns = kwargs
            kwargs = {}
        super().__init__(prefix=None, postfix=None, **kwargs)
        if isinstance(columns, dict):
            self.names = list(columns.keys())
            columns = columns.values()
        else:
            self.names = None
        if header is None:
            header = bool(self.names)
        self.header = header

        if group_size:
            if not grouping:
                grouping = True
        self.group_size = group_size
        self.group_size_format = group_size_format

        self.sequence = Sequence(
            *columns, format=format, format_all=format_all, condition=row_condition, default_values=default_values
        )
        if repeat_sparse:
            if self.names:
                repeat_sparse = [i for i, name in enumerate(self.names) if name in repeat_sparse]
            self.repeat_sparse_sequence = Sequence(
                *(c for i, c in enumerate(columns) if i in repeat_sparse),
                format=format,
                format_all=format_all,
                condition=row_condition,
                default_values=default_values,
            )
        self.repeat_sparse = repeat_sparse

        self.flatten = flatten
        self.free_header = free_header

        self.named_result = named_result
        self.length = length
        self.fast_numeric = fast_numeric
        self.value_codes = value_codes or {}
        self.numbering = SpecialColumn(self, numbering, numbering_label, numbering_format)
        self.free_numbering = free_numbering
        self.grouping = SpecialColumn(self, grouping, grouping_label, grouping_format)
        self.groups_as_list = bool(self.grouping) and (groups_as_list if groups_as_list is not None else not group_size)

    def special_columns(self):
        if self.grouping:
            yield self.grouping
        if self.numbering:
            yield self.numbering

    def _grammar(self, param_name=False):
        if self.fast_numeric:
            from .regex_table import RegexNumericTable
            return RegexNumericTable(self)

        line = self.sequence.grammar(param_name)

        for i in self.special_columns():
            line = i.add_grammar(line)

        if self.repeat_sparse:
            line = line | self.repeat_sparse_sequence.grammar(param_name)

        newline = copy.deepcopy(line_end)
        grammar = delimitedList(line, newline)

        if self.group_size:
            # Keep the header value in this parse's tokens, not on a shared
            # grammar element. The grouping action consumes it below.
            grp_size = Unsigned.I.grammar().copy().add_condition(
                lambda x: x[0] > 0, message="Group size must be positive"
            )
            grammar = pp.Suppress(pp.CaselessKeyword(self.group_size)) + grp_size + pp.Suppress("\n") + grammar

        if self.header:
            if self.free_header:
                fh = pp.SkipTo(newline) + newline
                if callable(self.free_header):
                    fh.add_condition_ex(
                        lambda x: self.free_header(x[0]),
                        lambda x: f"This is not an allowed header for table {param_name}: {x[0]}",
                    )
                grammar = pp.Suppress(fh) + grammar
            else:

                def names():
                    for n in self.names:
                        if " " in n:
                            """ multiple column headers for one column are allowed
                          -- see Occupation section"""
                            yield from map(pp.CaselessKeyword, n.split(" "))
                        elif n != "":
                            yield pp.CaselessKeyword(n)

                header = pp.And(list(names()))
                for i in self.special_columns():
                    header = i.add_header_grammar(header)
                grammar = pp.Suppress(header + pp.LineEnd()) + grammar

        def data_numbering(s, loc, x):
            datas = x[1::2]
            if not self.free_numbering:
                should_be = [*range(1, len(datas) + 1)]
                if not x[::2] == should_be:
                    raise pp.ParseException(s, loc, "The first column should contain row numbering")
            return tabelize(datas)

        def data_grouping(s, loc, data):
            group_size = data[0]
            data = data[1:]
            out = []
            curr = []
            c = 0
            if len(data) % (2 * group_size):
                raise pp.ParseException(
                    s, loc, f"The data in the table should be grouped by groups of length {group_size}."
                )
            for i in range(0, len(data), 2):
                c += 1
                if c > group_size:
                    out.append(tabelize(curr))
                    curr = []
                    c = 1
                if data[i] != c:
                    raise pp.ParseException(
                        s,
                        loc,
                        "The value in the first column should "
                        "be a row numbering within a group of a length {group_size}."
                        f"{data[i]} encountered, {c} expected.",
                    )
                curr.append(data[i + 1])
            out.append(tabelize(curr))
            if self.groups_as_list:
                return [out]
            else:
                return np.asarray(out, dtype=self._numpy_type)

        def data_numbering_grouping(s, loc, data):
            if self.group_size:
                group_size = data[0]
                data = data[1:]
            if len(data) == 0:
                return data

            def numbering_error(i, expected):
                raise pp.ParseException(
                    s,
                    loc,
                    "The value in the first column should "
                    "be a monotone numbering of a groups. "
                    "On the {i//3+1}th row, {data[i]} encountered, {expected} expected.",
                )

            val = data[0]
            if val != 1:
                numbering_error(0, "1")
            out = []
            curr = []
            grp = 0
            for i in range(0, len(data), 3):
                if data[i] != val:
                    if data[i] != val + 1:
                        numbering_error(i, f"'{val}' or '{val + 1}'")
                    out.append(tabelize(curr))
                    curr = []
                    val = data[i]
                    grp = 0
                grp += 1
                if data[i + 1] != grp:
                    raise pp.ParseException(
                        s,
                        loc,
                        "The value in the second column should "
                        "be a row numbering within a group. "
                        f"{data[1 + 1]} encountered, {grp} expected.",
                    )
                curr.append(data[i + 2])
            out.append(tabelize(curr))
            if self.group_size:
                for i, g in enumerate(out):
                    if len(g) != group_size:
                        raise pp.ParseException(
                            s,
                            loc,
                            f"The group {i // 3 + 1} should have {group_size} members, it has {len(g)}.",
                        )
            if self.groups_as_list:
                return [out]
            else:
                return np.asarray(out, dtype=self._numpy_type)

        def tabelize(x):
            if self.repeat_sparse and len(x):
                ln = len(self.repeat_sparse)
                vals = iter(x)
                prev = next(vals)
                out = [prev]
                for line in vals:
                    if len(line) == ln:
                        add = list(prev)
                        for si, di in enumerate(self.repeat_sparse):
                            add[di] = line[si]
                        out.append(tuple(add))
                    else:
                        out.append(line)
                        prev = line
                x = out

            out = np.array(x, dtype=self._numpy_type)
            if self.flatten:
                out = out.ravel()
            return out

        if self.numbering:
            if self.grouping:
                grammar.add_parse_action(data_numbering_grouping)
            else:
                grammar.add_parse_action(data_numbering)
        elif self.grouping:
            grammar.add_parse_action(data_grouping)
        else:
            grammar.add_parse_action(tabelize)
        return grammar

    def _string(self, data):
        out = []
        if self.header:
            names = ((i[1] if isinstance(i, tuple) else i) for i in self.names)
            formated = (t.format_string(n) for n, t in zip(names, self.sequence.types))
            header = " ".join(formated)
            for i in self.special_columns():
                header = i.header() + header
            out.append(header)

        if self.group_size:
            out.append(
                self.group_size_format.format(self.group_size, len(data[0]) if data is not None and len(data) else 1)
            )

        def line(row, prefix):
            line = self.sequence.string(row)
            if prefix:
                line = prefix + line
            out.append(line)

        def unflatten(val):
            if val.ndim == 1 and not isinstance(self._numpy_type, list):
                ln = len(self.sequence)
                val = val.reshape(len(val) // ln, ln)
            return val

        if self.grouping:
            for n, group in enumerate(data, 1):
                for g, d in enumerate(unflatten(group), 1):
                    line(d, self.grouping.format_string(n) + self.numbering.format_string(g))
        else:
            for n, d in enumerate(unflatten(data), 1):
                line(d, self.numbering.format_string(n))

        return "\n".join(out)

    def _validate(self, value, why="set"):
        def validate(value):
            if not isinstance(value, np.ndarray):
                return f"Numpy array as a value required {value.__class__} given"
            dtype = self._numpy_type
            dim = 1 if isinstance(dtype, list) or self.flatten else 2
            if len(value.shape) != dim:
                return f"The array should have dimension={dim}, it has dimension {len(value.shape)}"
            if value.dtype != dtype:
                return f"The data type of the value should be {dtype}, it is {value.dtype}"
            if dim == 2 and value.shape[1] != len(self.sequence.types):
                return f"The array is required to have {len(self.sequence.types)} columns, it has {value.shape[1]}"
            return True

        if not self.grouping:
            out = validate(value)
            if out is not True:
                return out
        else:
            if not isinstance(value, (list, np.ndarray)):
                return f"The grouped table accepts list of table data as a value, {value.__class__} have been given."
            for i, d in enumerate(value):
                out = validate(d)
                if out is not True:
                    return f"The {i + 1}th table has invalid data: {out}"
            size = None
            if self.group_size:
                for i, d in enumerate(value):
                    if size is None:
                        size = len(d)
                    else:
                        if size != len(d):
                            return f"Size of the {i + 1}th table should be same as of the first one, i.e. {size}"

        if self.length is not None and self.length != len(value):
            return f"The array is required to have {self.length} rows, it has {len(value)}"
        return True

    def convert(self, value):
        if self.groups_as_list:
            value = [np.asarray(v, dtype=self._numpy_type) for v in value]
        return np.asarray(value, dtype=self._numpy_type)

    @cached_property
    def numpy_type(self):
        if self.groups_as_list:
            return object
        return self._numpy_type

    @cached_property
    def _numpy_type(self):
        types = self.sequence.types
        if not self.named_result:
            dtype = types[0].numpy_type
            for t in types[1:]:
                if t.numpy_type != dtype:
                    if self.named_result is False:
                        raise ValueError(
                            "The table should not have structured dtype, but has columns have different types"
                        )
                    break
            else:
                return dtype
        names = self.names or itertools.repeat("")
        return list(zip(names, (i.numpy_type for i in types)))

    def number_of_columns(self):
        return len(self.sequence.types)

    def zero_data(self, length):
        """Return array of zeros with the given number of rows and
        with the dtype of the table
        """
        dtype = self.numpy_type
        if isinstance(dtype, list):
            return np.zeros(length, dtype)
        else:
            return np.zeros((length, self.number_of_columns()), dtype)

    def grammar_name(self):
        if self.names:
            data = " ".join((f"{i}:{j.grammar_name()}" for i, j in zip(self.names, self.sequence.types)))
        else:
            data = self.sequence.grammar_name()
        return f"<TABLE of {data}>"

    is_the_same_value = staticmethod(compare_numpy_values)


set_of_integers = SetOf(Integer.I)
""" A standard grammar type instance for array of integers (of any length, used by variant types) """

set_of_reals = SetOf(Real.I)
""" A standard grammar type instance for array of reals (of any length, used by variant types) """

complex_number = Complex.I = Complex()  # NOQA E741
""" A standard grammar type instance for complex numbers """
