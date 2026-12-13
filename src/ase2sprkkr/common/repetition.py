"""Definitions of the supported configuration-item repetition modes."""

from collections.abc import Mapping
from enum import Enum, nonmember
from numbers import Integral
from typing import Callable, TYPE_CHECKING, Union
from pyparsing import DelimitedList, Empty, Optional
import numpy as np

from .misc import as_integer
from .dependencies import DependentValue
from .parsing_results import ArrayKey, DefArrayKey, DefDictKey, DictKey, IgnoredKey, Key, RepeatedKey
from .grammar import dependent_forward, generate_grammar, TokenConverter
from .warnings import DataValidityError

if TYPE_CHECKING:
    from .options import Option


class Repeated(Enum):
    """Describe how repeated configuration items are parsed and stored."""

    @nonmember
    class Type(Enum):
        """Storage used for a repeated item."""

        NO = None
        ARRAY = np.ndarray
        LIST = list
        DICT = dict

        def __bool__(self):
            return self.value is not None

        @staticmethod
        def assignment_keys(values, key):
            """Select whole occurrences, preserving native vectorized assignment when possible."""
            if isinstance(key, tuple) and len(key) == 1:
                key = key[0]
            if (key is None or isinstance(key, (tuple, bool, np.bool_))
                    or isinstance(key, (list, np.ndarray)) and np.ndim(key) != 1):
                raise IndexError("Repeated option indices select whole occurrences")
            native = isinstance(values, np.ndarray) and (values.ndim > 1 or values.dtype != object)
            if isinstance(key, slice):
                indices = range(*key.indices(len(values)))
                if not indices:
                    return ()
                return (key,) if native else indices
            if isinstance(key, (int, np.integer)) or native:
                if isinstance(key, list) and not key:
                    return ()
                if isinstance(key, (list, np.ndarray)):
                    key = np.asarray(key)
                    if (key.dtype.kind in "biu" and not key.size
                            or key.dtype.kind == "b" and len(key) == len(values) and not key.any()):
                        return ()
                return (key,)
            return np.atleast_1d(np.arange(len(values))[key]).flat

        def is_collection(self, value):
            """Whether an explicit dangerous value describes separate occurrences."""
            if self is self.DICT:
                return isinstance(value, Mapping)
            return self in (self.ARRAY, self.LIST) and isinstance(value, (list, tuple, np.ndarray))

        def map(self, values, function):
            """Apply a function to each occurrence, preserving its key."""
            if self is self.DICT:
                return {k: function(v) for k, v in values.items()}
            return [function(v) for v in values]

    @nonmember
    class Numbering(Enum):
        """Numbering used by an item name."""

        NO = 0
        YES = 1
        WITH_DEFAULT = 2

        def __bool__(self):
            return self.value > 0

        @property
        def has_default(self):
            return self.value == 2

    def __init__(
        self,
        type: Type,
        key_type: Union[Key, callable] = Key.NONE,
        is_numbered: Numbering = Numbering.NO,
        has_header: bool = True,
    ):
        self.type = type
        self.key_type = key_type
        self.is_numbered = is_numbered
        self.has_header = has_header

    def __bool__(self):
        return self.type != self.Type.NO

    @property
    def grammar_numbering(self):
        """Numbering syntax accepted by the parser."""
        return self.is_numbered

    @property
    def numbering_condition(self):
        """Condition controlling output numbering, if there is one."""
        return None

    def numbering_for(self, option: "Option") -> "ase2sprkkr.common.repetition.Repeated.Numbering":
        """Return the numbering to use when writing ``option``."""
        return self.is_numbered

    @staticmethod
    def NUMBERED_IF(
        condition: Callable[["Option"], bool]
    ) -> "RepeatedNumberedIf":
        """Create a dense repetition numbered when ``condition(option)`` is true."""
        return RepeatedNumberedIf(condition)

    @classmethod
    def create(cls, value, default):
        if value is False:
            return cls.NO
        if value is True:
            return default
        if isinstance(value, str):
            return cls[value]
        return value

    @property
    def is_array(self):
        return self.type in (self.Type.ARRAY, self.Type.LIST)

    @property
    def is_dict(self):
        return self.type == self.Type.DICT

    NO = Type.NO
    IGNORED = (Type.NO, IgnoredKey)
    LIST = (Type.LIST, RepeatedKey)
    ARRAY = (Type.ARRAY, RepeatedKey)
    REPEATED = ARRAY
    LIST_SECTION = (Type.LIST, Key.NONE, Numbering.NO, False)
    DICT_SECTION = (Type.DICT, Key.NONE, Numbering.NO, False)
    NUMBERED = (Type.ARRAY, ArrayKey, Numbering.YES)
    DICT = (Type.DICT, DictKey, Numbering.YES)
    DEFAULTDICT = (Type.DICT, DefDictKey, Numbering.WITH_DEFAULT)

    def dictionary_updates(self, name, value):
        """Expand a dictionary assignment and normalize its native keys."""
        if isinstance(name, slice):
            start, step = name.start or 1, name.step or 1
            try:
                stop = name.stop or start + step * len(value)
                entries = zip(range(start, stop, step), value)
            except (TypeError, ValueError):
                if name.stop is None:
                    raise KeyError("To set a numbered array slice to one value, the slice end has to be specified")
                entries = ((key, value) for key in range(start, name.stop, step))
        else:
            entries = ((key, value) for key in (name if isinstance(name, (list, tuple)) else (name,)))

        return dict(entries)

    def dictionary_key(self, key):
        if self.is_numbered.has_default and key == "def":
            return key
        try:
            key = as_integer(key)
        except TypeError as exc:
            raise KeyError("Numbered array indexes can be only integers, lists or slices") from exc
        if key < 1:
            raise KeyError("Numbered array indexes has to be greater than zero")
        return key


class RepeatedNumberedIf:
    """Dense repetition whose output numbering is selected at runtime.

    The parser accepts both ``NAME`` and ``NAME<number>`` because the option
    controlling the condition may occur later in the input. Values are always
    stored as an array; ``condition(option)`` only controls validation
    and the spelling used for output.
    """

    type = Repeated.Type.ARRAY
    key_type = DefArrayKey
    is_numbered = Repeated.Numbering.YES
    grammar_numbering = Repeated.Numbering.WITH_DEFAULT
    has_header = True

    def __init__(self, condition: Callable[["Option"], bool]) -> None:
        """Store the one-argument runtime numbering ``condition``."""
        if not callable(condition):
            raise TypeError("The NUMBERED_IF condition has to be callable")
        self.numbering_condition = condition

    def __bool__(self):
        return True

    @property
    def is_array(self):
        return True

    @property
    def is_dict(self):
        return False

    def numbering_for(self, option: "Option") -> "ase2sprkkr.common.repetition.Repeated.Numbering":
        """Evaluate numbering for runtime ``option``."""
        return (
            Repeated.Numbering.YES
            if self.numbering_condition(option)
            else Repeated.Numbering.NO
        )


class RepeatedItemGrammar:
    """ Base class for repetition handling grammar constructors """
    @staticmethod
    def create(repeated, count):
        if not repeated:
            return NotRepeatedItemGrammar.I
        if count is None:
            return AnyRepeatedItemGrammar.I
        if isinstance(count, (int, tuple)):
            return ConstRepeatedItemGrammar(count)
        if isinstance(count, RepeatedItemGrammar):
            return count.copy()
        return VariableRepeatedItemGrammar(count)

    def apply_hooks(self, container):
        """ Apply any grammar hooks to the container - use for dynamic parsing. """
        pass

    def grammar(self, grammar, delimiter):
        """ Returns a grammar for repeated item """
        raise NotImplementedError()

    def parsed_upper_bound(self):
        """Return a parser-local accessor for a bounded repetition, if any."""
        return None

    def copy(self):
        return self

    def validate(self, item, count, why):
        """ Validate the number of items in the container """
        pass

    @staticmethod
    def _delimited_list(grammar, delimiter, min=None, max=None):
        if min == max == 0:
            return Empty().set_parse_action(lambda _s, _loc, _: [])
        if min == max == 1:
            #pyparsing has a bug for DelimitedList(min=1, max=1)
            return TokenConverter(grammar).add_parse_action(lambda _s, _loc, x: x.as_list())
        if min == 0:
            return Optional(RepeatedItemGrammar._delimited_list(grammar, delimiter, 1, max))
        return DelimitedList(grammar, delimiter, min=min, max=max).set_parse_action(lambda _s, _loc, x: x.as_list())

class NotRepeatedItemGrammar(RepeatedItemGrammar):
    """ Crammar constructor for ordinaryu not-repeated item"""

    def grammar(self, grammar, delimiter):
        return grammar

    def apply_hooks(self, container):
        pass

NotRepeatedItemGrammar.I = NotRepeatedItemGrammar()


class AnyRepeatedItemGrammar(RepeatedItemGrammar):
    """ Grammar constructor for item with any number of repetition """

    def grammar(self, grammar, delimiter):
        return self._delimited_list(grammar, delimiter or '')

AnyRepeatedItemGrammar.I = AnyRepeatedItemGrammar()

class ValidatedRepeatedItemGrammar(RepeatedItemGrammar):

    def limits(self, item):
        raise NotImplementedError()

    def validate(self, item, count, why):
        if why == "grow" and not isinstance(self, ConstRepeatedItemGrammar):
            return  # Dynamic bounds are checked only after dependent values settle.
        lower, upper = self.limits(item)

        if (why != "grow" and lower is not None and count < lower
                or upper is not None and count > upper):
            if lower is None:
                requirement = f"at most {upper}"
            elif upper is None:
                requirement = f"at least {lower}"
            elif lower == upper:
                requirement = f"exactly {lower}"
            else:
                requirement = f"between {lower} and {upper}"
            path = item._get_path()
            return DataValidityError(f"Item {path} has to occur {requirement} times",
                                     path=path)


class ConstRepeatedItemGrammar(ValidatedRepeatedItemGrammar):
    """ Grammar constructor for item with const number of items """

    def __init__(self, count):
        self.count = (count, count) if isinstance(count, int) else count

    def limits(self, item):
        return self.count

    def grammar(self, grammar, delimiter):
        return self._delimited_list(grammar, delimiter or '', self.count[0], self.count[1])

    def parsed_upper_bound(self):
        return lambda: self.count[1]


class VariableRepeatedItemGrammar(ValidatedRepeatedItemGrammar):
    """ Grammar constructor for an item with variable number of items """

    def __init__(self, count):
        self.dependency = DependentValue.create(count)
        self.count = self.dependency

    @staticmethod
    def _limits(value):
        if isinstance(value, Integral):
            value = int(value)
            return value, value
        return value

    def limits(self, item):
        return self._limits(self.dependency.runtime_value(item))

    def apply_hooks(self, container):
        self.dependency.bind(container, self._set_count)

    def _set_count(self, value, state):
        lower, upper = self._limits(value)
        state["upper"] = upper
        with generate_grammar():
            state["forward"] << self._delimited_list(
                state["item_grammar"], state["delimiter"], lower, upper
            )

    def grammar(self, grammar, delimiter):
        if not self.dependency.hooks:
            missing = ", ".join(self.dependency.paths)
            raise KeyError(f"No repeated_count dependencies found: {missing}")

        state = self.dependency.grammar_state()
        if "forward" not in state:
            state["forward"] = dependent_forward()
        state["item_grammar"] = grammar
        state["delimiter"] = delimiter or ''
        return state["forward"]

    def parsed_upper_bound(self):
        state = self.dependency.grammar_state()
        return lambda: state["upper"]

    def copy(self):
        return VariableRepeatedItemGrammar(self.dependency)
