"""Grammar types for array, sequences and tables"""

from collections import namedtuple, abc
import numpy as np
import pyparsing as pp
import itertools
import copy
from typing import List, Optional, Union

from ..grammar import generate_grammar, delimitedList, line_end, White, Forward
from .grammar_type import GrammarType, compare_numpy_values, type_from_type, type_from_default_value, TypedGrammarType
from ..decorators import add_to_signature, cached_property
from .basic import Integer, Real, Unsigned, QString, real, real_with_inf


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
          Structural length (exact grammar and fixed NumPy shape). Unlike validation
          bounds, structural lengths are never adapted.

        min_length
          The minimal allowed length of a variable-length list.

        max_length
          The maximal allowed length of a variable-length list; adaptation may truncate it.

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
        if length is not None:
            if min_length is not None or max_length is not None:
                raise ValueError("length cannot be combined with min_length or max_length")
            if length <= 0:
                raise ValueError("Structural length must be positive")
        self.length = length
        self.min_length = length if length is not None else min_length
        self.max_length = length if length is not None else max_length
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
            grammar = pp.Word(pp.nums).set_parse_action(lambda _s, _loc, t: int(t[0])) + pp.ZeroOrMore(delimiter + grammar)

            def check(s, loc, x):
                if len(x) != x[0] + 1:
                    raise pp.ParseException(s, loc, "Wrong number of list items")
                return x[1:]

            grammar.set_parse_action(check)
        elif self.length is not None:
            if delimiter:
                g2 = delimiter + grammar
                grammar = grammar + g2 * (self.length - 1)
            else:
                grammar = grammar * self.length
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
        def assemble(s, loc, tokens):
            # Also enforce structural length for special grammars (e.g. write_length).
            if self.length is not None and len(tokens) != self.length:
                raise pp.ParseException(s, loc, f"Expected {self.length} array items")
            try:
                return [self.assemble(map(self.check_item, tokens))]
            except (TypeError, ValueError, OverflowError) as error:
                raise pp.ParseException(s, loc, str(error)) from error
        grammar.add_parse_action(assemble)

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
        if self.length is not None:
            return f"{self.length}*{gn}"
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

    def _validate(self, value, why="set", updates=None):
        if callable(self.as_list):
            cls = self.as_list
        elif self.as_list:
            cls = list
        else:
            cls = np.ndarray
        if not isinstance(value, cls):
            return f"A value of the {cls} type is required, a {value.__class__} is given"

        for i, v in enumerate(value) if updates is None else updates:
            try:
                self.type.validate(v, why=why)
            except ValueError as e:
                raise ValueError("Value {} in the set is incorrect: {}".format(i, str(e))) from e
        if self.min_length is not None and len(value) < self.min_length:
            return f"The array should be at least {self.min_length} items long, it has {len(value)} items"
        if self.max_length is not None and len(value) > self.max_length:
            return f"The array can not have more than {self.max_length} items, it has {len(value)} items"
        return True

    def assemble(self, values):
        """Assemble canonical child values without converting them again."""
        if self.as_list:
            return self.as_list(values) if callable(self.as_list) else list(values)

        return self.type.array_from_values(values)

    def check_item(self, value):
        return value if self.as_list else self.type.check_array_item(value)

    def prepare_item(self, value):
        return self.check_item(self.type.convert(value))

    def indexed_updates(self, current, key, value):
        value = self.check_array_assignment(current, self.prepare_item(value))
        if isinstance(current, list) and isinstance(key, slice):
            for index in range(*key.indices(len(current))):
                yield index, value
        else:
            yield key, value

    def validate_indexed(self, value, updates, **kwargs):
        """Validate changed items; subclasses overriding validate must override this too."""
        if (self.condition or type(self)._validate is not Array._validate
                or any(not isinstance(key, (int, np.integer)) or isinstance(key, bool)
                       for key, _ in updates)):
            return self.validate(value, **kwargs)
        result = self._validate(value, kwargs.get("why", "set"),
                                ((key, value[key]) for key, _ in updates))
        if result is not True:
            raise ValueError(result)

    def adapt(self, value):
        if self.length is None and self.max_length is not None:
            if isinstance(value, np.ndarray) and value.ndim and len(value) > self.max_length:
                return value[:self.max_length].copy()
            if isinstance(value, abc.Sequence) and not isinstance(value, (str, bytes, bytearray)):
                if len(value) > self.max_length:
                    return value[:self.max_length]
        return value

    def _convert(self, value):
        if isinstance(value, abc.Mapping):
            raise ValueError(f"An array-like value is required, mapping {type(value).__name__} is not allowed")
        if not self.as_list:
            if self.type.can_reuse_array(value):
                return value
            if not hasattr(value, "__iter__"):
                value = [value]
        return self.assemble(map(self.prepare_item, value))

    _dtype_preserving_convert = _convert
    is_the_same_value = staticmethod(compare_numpy_values)

    copy_value = staticmethod(copy.deepcopy)

    @property
    def preserves_dtype_values(self):
        return super().preserves_dtype_values and self.type.preserves_dtype_values

    def numpy_dtype(self):
        if not self.as_list and self.length is not None:
            dtype, shape = self.type.numpy_dtype()
            return dtype, (self.length,) + shape
        return object, ()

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

    def _suppress(_s, _loc, x):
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
            item.add_parse_action(lambda _s, _loc, x: self.type._finish_conversion(x[0]))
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

class Complex(TypedGrammarType):
    numpy_type = complex

    @add_to_signature(TypedGrammarType.__init__)
    def __init__(self, delimiter="", *, allow_inf=False, nan=None, **kwargs):
        component = (real_with_inf if allow_inf else real) if nan is None else Real(allow_inf=allow_inf, nan=nan)
        self.data = Array(component, length=2, delimiter=delimiter, **kwargs)
        self._build_grammar()
        super().__init__()

    def _build_grammar(self):
        self._grammar = self.data.grammar().set_parse_action(self._parse_complex_tokens)

    def _parse_complex_tokens(self, _s, _loc, tokens):
        return complex(*tokens[0])

    def __getstate__(self):
        state = self.__dict__.copy()
        state.pop("_grammar", None)
        return state

    def __setstate__(self, state):
        self.__dict__.update(state)
        self._build_grammar()

    def _convert(self, value):
        return complex(value)

    _dtype_preserving_convert = _convert

    def _validate(self, value, why="set"):
        if not isinstance(value, (complex, np.complexfloating)):
            return f"A complex value required, {value} given."
        self.data.type.validate(value.real, why=why)
        return self.data.type.validate(value.imag, why=why)

    def _grammar_name(self):
        return "{complex (as 2 reals)}"

    def _string(self, val):
        # Native fields can touch when the second component has a sign.
        # Always separate the components when writing an unrestricted pair.
        delimiter = self.data.delimiter_str or " "
        return delimiter.join(self.data.type.string(v) for v in (val.real, val.imag))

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
                g = g | pp.Empty().set_parse_action(lambda _s, _loc, x: type.default_value)
            return g

        grammars = [grm(i) for i in self.types]
        grammar = pp.And(grammars).set_parse_action(lambda _s, _loc, x: [self.value_constructor(*x)])
        if self.allowed_values is not None:
            grammar.add_condition_ex(
                lambda x: x[0] in self.allowed_values, lambda x: f"{x[0]} is not in the list of allowed values"
            )
        return grammar

    def _validate(self, value, why="set"):
        if not isinstance(value, (self.value_type)) or len(value) != len(self.types):
            return f"A tuple of {len(self.types)} values is required"
        for i, j in zip(self.types, value):
            # A declared omitted field must remain valid after parsing.
            reason = ("parse" if self.default_values and i.default_value is not None
                      and i.is_the_same_value(j, i.default_value) else why)
            i.validate(j, why=reason)
        return True

    def _convert(self, value):
        if len(value) != len(self.types):
            raise ValueError(f"A sequence of {len(self.types)} values is required")
        return self.value_constructor(*(t.convert(v) for t, v in zip(self.types, value)))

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

    def get_option_index(self, value, key):
        return value[self._option_index(key)]

    def value_with_updated_item(self, current, key, value):
        key = self._option_index(key)
        values = list(current)
        if isinstance(key, slice):
            types, value = self.types[key], list(value)
            if len(types) != len(value):
                raise ValueError("A sequence slice must retain its length")
            values[key] = [t.convert(v) for t, v in zip(types, value)]
        else:
            values[key] = self.types[key].convert(value)
        return self.value_constructor(*values)

    def option_attribute_index(self, name):
        if self.names:
            return self.names.get(name)
        return None

    def copy_value(self, value):
        return None if value is None else self.value_constructor(*(t.copy_value(v) for t, v in zip(self.types, value)))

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
            True requires a structured array; False requires a homogeneous array.
            If None (default), use a homogeneous array when all column NumPy
            dtypes match, otherwise a structured array.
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
                lambda _s, _loc, x: x[0] > 0, message="Group size must be positive"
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

        def numbered_rows(s, loc, entries, free=False):
            rows = []
            for index, (number, row) in enumerate(entries, 1):
                if not free and number != index:
                    raise pp.ParseException(s, loc, f"Row number {number}, expected {index}")
                rows.append(row)
            return expand_sparse(s, loc, rows)

        def data_numbering(s, loc, x):
            return self.assemble(numbered_rows(s, loc, zip(x[::2], x[1::2]), self.free_numbering))

        def data_grouping(s, loc, data):
            size = None
            if self.group_size or not self.numbering:
                size, data = data[0], data[1:]
            if self.numbering:
                entries = zip(data[::3], data[1::3], data[2::3])
            else:
                if len(data) % (2 * size):
                    raise pp.ParseException(s, loc, f"The data in the table should be grouped by groups of length {size}.")
                entries = ((i // size + 1, n, row) for i, (n, row) in enumerate(zip(data[::2], data[1::2])))
            out = []
            groups = itertools.groupby(entries, key=lambda row: row[0])
            for index, (number, group) in enumerate(groups, 1):
                if number != index:
                    raise pp.ParseException(s, loc, f"Group number {number}, expected {index}")
                rows = numbered_rows(s, loc, ((n, row) for _, n, row in group))
                if size is not None and len(rows) != size:
                    raise pp.ParseException(s, loc, f"The group {index} should have {size} members, it has {len(rows)}.")
                out.append(rows)
            return [self.assemble(out)]

        def expand_sparse(s, loc, x):
            if self.repeat_sparse and len(x):
                rows = iter(x)
                prev = next(rows)
                out = [prev]
                for line in rows:
                    if len(line) == len(self.repeat_sparse):
                        row = list(prev)
                        for index, cell in zip(self.repeat_sparse, line):
                            row[index] = cell
                        line = tuple(row)
                    else:
                        prev = line
                    out.append(line)
                x = out

            try:
                return [self.check_item(row) for row in x]
            except (TypeError, ValueError, OverflowError) as error:
                raise pp.ParseException(s, loc, str(error)) from error

        if self.grouping:
            grammar.add_parse_action(data_grouping)
        elif self.numbering:
            grammar.add_parse_action(data_numbering)
        else:
            grammar.add_parse_action(lambda s, loc, x: self.assemble(expand_sparse(s, loc, x)))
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

        for n, group in enumerate(data if self.grouping else (data,), 1):
            for g, d in enumerate(self._rows(group), 1):
                line(d, self.grouping.format_string(n) + self.numbering.format_string(g))

        return "\n".join(out)

    def _validate(self, value, why="set"):
        def validate(value):
            if not isinstance(value, np.ndarray):
                return f"Numpy array as a value required {value.__class__} given"
            dtype = self._numpy_type
            dim = 1 if dtype.names is not None or self.flatten else 2
            if len(value.shape) != dim:
                return f"The array should have dimension={dim}, it has dimension {len(value.shape)}"
            if value.dtype != dtype:
                return f"The data type of the value should be {dtype}, it is {value.dtype}"
            if dim == 2 and value.shape[1] != len(self.sequence.types):
                return f"The array is required to have {len(self.sequence.types)} columns, it has {value.shape[1]}"
            if self.fast_numeric:
                # The bulk parser bypasses scalar validation. Delegate only
                # nonfinite floating-point values to the column's validator.
                for i, column in enumerate(self.sequence.types):
                    data = value[dtype.names[i]] if dtype.names is not None else value[:, i]
                    if data.dtype.kind in "fc":
                        for item in data[~np.isfinite(data)]:
                            column.validate(item, why=why)
                for name, codes in self.value_codes.items():
                    if not np.isin(value[name], tuple(codes)).all():
                        return f"Invalid coded values in column {name}"
            elif why != "parse":
                for row in self._rows(value):
                    self.sequence.validate(tuple(row.tolist()), why=why)
            return True

        if self.grouping and not isinstance(value, (list, np.ndarray)):
            return f"The grouped table accepts list of table data as a value, {value.__class__} have been given."
        for i, d in enumerate(value if self.grouping else (value,), 1):
            out = validate(d)
            if out is not True:
                return f"The {i}th table has invalid data: {out}" if self.grouping else out
            if self.group_size and len(d) != len(value[0]):
                return f"Size of the {i}th table should be same as of the first one, i.e. {len(value[0])}"

        if self.length is not None and self.length != len(value):
            return f"The array is required to have {self.length} rows, it has {len(value)}"
        return True

    def assemble(self, values):
        def rows(values):
            out = np.asarray(values, dtype=self._numpy_type)
            if not out.size and out.dtype.names is None:
                out = out.reshape(-1, len(self.sequence))
            return out.ravel() if self.flatten else out

        if not self.grouping:
            return rows(values)
        groups = [rows(group) for group in values]
        return groups if self.groups_as_list else np.asarray(groups, dtype=self._numpy_type)

    def _rows(self, values):
        if self.flatten and self._numpy_type.names is None:
            return np.asarray(values).reshape(-1, len(self.sequence))
        return values

    def check_item(self, row, dtype=None):
        dtypes = self._column_dtypes if dtype is None or dtype == self._numpy_type else (
            tuple(dtype.fields[name][0] for name in dtype.names) if dtype.names is not None
            else (dtype,) * len(self.sequence.types))
        for field, dtype, cell in zip(self.sequence.types, dtypes, row):
            field.check_array_item(cell, (dtype, ()))
        return row

    def prepare_item(self, row):
        return self.check_item(self.sequence.convert(row))

    def _convert(self, values):
        dtype = self._numpy_type
        ndim = 1 if dtype.names is not None or self.flatten else 2
        if (isinstance(values, np.ndarray) and not dtype.hasobject and values.dtype == dtype
                and values.ndim == ndim + bool(self.grouping) and not self.groups_as_list
                and self.sequence.after_convert is None
                and all(field.preserves_dtype_values for field in self.sequence.types)):
            return values

        def rows(group):
            return list(map(self.prepare_item, self._rows(group)))

        return self.assemble([rows(group) for group in values] if self.grouping else rows(values))

    copy_value = staticmethod(copy.deepcopy)

    def get_option_index(self, value, key):
        if isinstance(key, tuple) and not self.grouping and not self.flatten:
            row, column = key
            if isinstance(column, str):
                column = (self.names or ()).index(column)
            if value.dtype.names and isinstance(column, (int, np.integer)):
                return value[value.dtype.names[column]][row]
            key = row, column
        return value[key]

    def indexed_updates(self, current, key, value):
        """Prepare replacements for the selected rows or cells."""
        if self.grouping or self.flatten:
            raise ValueError("Indexed assignment requires an ungrouped, unflattened table")
        key, column = key if isinstance(key, tuple) else (key, None)
        if isinstance(column, str):
            column = (self.names or ()).index(column)
        if column is not None and not isinstance(column, (int, np.integer)):
            raise TypeError("Expected a single table column")
        if isinstance(key, slice):
            indices, values = range(*key.indices(len(current))), list(value)
            if len(indices) != len(values):
                raise ValueError("A table slice must retain its length")
        else:
            indices, values = (key,), (value,)
        for index, item in zip(indices, values):
            if not isinstance(index, (int, np.integer)) or isinstance(index, (bool, np.bool_)):
                raise TypeError("Expected an integer table row index")
            if column is None:
                yield index, self.check_item(self.sequence.convert(item), current.dtype)
            else:
                field = self.sequence.types[column]
                dtype = current.dtype[current.dtype.names[column]] if current.dtype.names else current.dtype
                item = field.check_array_item(field.convert(item), (dtype, ()))
                if current.dtype.names:
                    row = current[index].copy()
                    row[column] = item
                    yield index, row
                else:
                    yield (index, column), item

    @property
    def numpy_type(self):
        return object if self.groups_as_list else self._numpy_type

    @cached_property
    def _column_dtypes(self):
        return tuple(np.dtype(object if shape else dtype) for dtype, shape in
                     (field.numpy_dtype() for field in self.sequence.types))

    @cached_property
    def _numpy_type(self):
        dtypes = self._column_dtypes
        if not self.named_result:
            if all(dtype == dtypes[0] for dtype in dtypes):
                return dtypes[0]
            if self.named_result is False:
                raise ValueError("The table should not have structured dtype, but has columns have different types")
        return np.dtype(list(zip(self.names or itertools.repeat(""), dtypes)))

    def numpy_dtype(self):
        return object, ()

    def number_of_columns(self):
        return len(self.sequence.types)

    def zero_data(self, length):
        """Return array of zeros with the given number of rows and
        with the dtype of the table
        """
        dtype = np.dtype(self.numpy_type)
        return np.zeros(length if dtype.names is not None else (length, self.number_of_columns()), dtype)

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
complex_with_inf = Complex(allow_inf=True)
""" A complex grammar type for numerical results that may contain infinity."""
