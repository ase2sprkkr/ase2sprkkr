"""Definition of value in configuration/output files,
that is generated from other values"""

from .configuration_definitions import RealItemDefinition
from .value_definitions import InheritingValueModifier
from .decorators import add_to_signature
from .options import Option
from .dangerous_values import DangerousValue
from .grammar_types import Integer
import copy
import numpy as np
import pyparsing as pp
from .parsing_results import ValidateKey
from typing import Any, Callable, Optional, Union
from .warnings import DataValidityError, DataValidityWarning, _DiscardInvalidValue
from .configuration_transaction import ConfigurationTransaction


_NO_KEY = object()


class LengthMismatchWarning(DataValidityWarning):
    """The sources of a derived length have temporarily inconsistent sizes."""


class BaseGeneratedValueDefinition(RealItemDefinition):
    """Base class for all generated values. It just set
    that it is generated."""

    is_generated = True
    """ Generated value - the value is computed from other values """
    is_stored = False
    """ This property sets, that this Value/Option is generated. """
    is_validated = False
    """ By default, there is nothing to check on generated values """

    result_class = Option
    """ The generated Values creates :class:`Option` """

    _grammar = None
    """ Do not generated grammar, since this item is not readed, but computed from other values. """

    item_type = "generated value"

    def _save_to_file(
        self,
        file,
        value,
        name_in_grammar=None,
        delimiter="",
    ):
        """Generated values are runtime views and are never written."""
        return False

    def __repr__(self):
        return f"<{self.name} (generated)>"

    def _generic_info(self):
        return f"Calculated value {self.name}"

    def data_description(self, verbose: Union[bool, str, int] = False, show_hidden: bool = False, prefix: str = ""):
        return ""


class GeneratedValueDefinition(BaseGeneratedValueDefinition):
    """Definition of a value computed from its runtime section.

    ``getter`` receives ``(section)`` for ordinary access and
    ``(section, key)`` for indexed access. ``setter``, when supplied, receives
    ``(section, value)`` or ``(section, value, key)``. A setter that needs the
    active transaction can obtain it using
    :meth:`ConfigurationTransaction.current`.
    """

    @add_to_signature(RealItemDefinition.__init__, prepend=True)
    def __init__(
        self,
        name: str,
        getter: Callable[..., Any],
        setter: Optional[Callable[..., None]] = None,
        **kwargs: Any,
    ) -> None:
        """Define ``name`` using its runtime ``getter`` and optional ``setter``."""
        super().__init__(name, **kwargs)
        self.getter = getter
        self._setter = setter

    @property
    def setter(self):
        if not self._setter:
            raise ValueError(f"Setting the value(s) of {self.name} is not allowed")
        return self._setter

    def copy_value(self, value, all_values=False):
        return copy.deepcopy(value)


class Length(InheritingValueModifier):
    """Derived count required in input when any source has a value by default."""

    is_generated = True
    is_validated = True
    is_stored = True

    @staticmethod
    def _length_is_optional(option: Option) -> bool:
        return all(source(all_values=True) is None for source in option._definition.sources(option._parent))

    def _resolve_is_optional(self, is_optional):
        return self._length_is_optional if is_optional is None else is_optional

    @staticmethod
    def _validate_length(option: Option, why: str) -> Optional[DataValidityWarning]:
        """Check length bounds and report all inconsistent source lengths together."""
        lengths = list(option._definition._source_lengths(option._parent))
        parsed = ConfigurationTransaction.parsed_values(option._parent)
        has_explicit_length = parsed is not None and option.structural_name in parsed.checks
        if has_explicit_length:
            length = parsed.checks[option.structural_name]
        elif lengths:
            length = lengths[0][1]
        else:
            return
        option._definition.validate(option, length, why)
        if any(size != length and not (length == 0 and size is None) for _, size in lengths):
            issue = LengthMismatchWarning if why in ("set", "setup") and parsed is None else DataValidityError
            details = ", ".join(f"{name}={size}" for name, size in lengths)
            reference = f" from {option.name}={length}" if has_explicit_length else ""
            return issue(f"Lengths differ{reference}: {details}")

    validators = (_validate_length.__func__,)

    def __init__(self, *of, type=None, resizable=False):
        """A resizable length coordinates source arrays using their item_defaults.

        Different source sizes warn during editing and setup; saving or parsing
        inconsistent lengths reports an error.

        Assigning zero or None, or clearing a source, resets sources in the
        same activity group to their declared defaults. Clearing propagates
        through explicitly set peers. Inactive sources do not participate in
        an active length and vice versa.
        """
        self.type = Integer(min=0) if type is None else type
        self.of = of
        self.resizable = resizable

    @property
    def _length(self):
        return next(modifier for modifier in self._modifiers if isinstance(modifier, Length))

    def added_to_parent(self, parent):
        super().added_to_parent(parent)
        if parent is not None:
            for source in self._length.of:
                parent._register_length_source(source, self)

    def sources(self, container):
        """Return sources in the same activity group as this length."""
        active = bool(container[self.structural_name].is_allowed())
        for name in self._length.of:
            source = container[name]
            if bool(source.is_allowed()) == active:
                yield source

    def _source_lengths(self, container):
        for source in self.sources(container):
            value = source(unpack=False, all_values=True)
            if source._definition.is_repeated or not isinstance(value, DangerousValue):
                value = DangerousValue.unwrap(value)
                yield source.name, None if value is None else len(value)

    def stage_generated(self, option, transaction, value, key=_NO_KEY):
        """Resize all sources atomically for an explicit length assignment."""
        length = self._length
        if not length.resizable:
            raise DataValidityError(
                f"{self.get_path()} is the length of {' and '.join(length.of)}: so it is generated automatically "
                "and can not be set."
            )
        try:
            if isinstance(value, DangerousValue):
                raise DataValidityError("A generated length cannot be dangerous")
            value = (0 if value is None or np.isscalar(value) and value == 0
                     else self.convert_value(option, value))
            self._check_resize_size(option, value)
            with transaction.savepoint():
                self._resize_sources(option, transaction, value)
        except DataValidityError as issue:
            transaction.validation.record_error(issue)

    def _check_resize_size(self, option, size):
        """Reject invalid allocation sizes before any source is resized."""
        maximum = getattr(self.type, "max", None)
        if (not isinstance(size, (int, np.integer)) or size < 0
                or size and maximum is not None and size > maximum):
            raise DataValidityError(f"Invalid resize length {size!r} for {option._get_path()}",
                                    path=tuple(option._get_path().split(".")))

    def _resize_sources(self, option, transaction, size, *, exclude=None):
        """Apply a previously checked size to the sources."""
        size = int(size)
        for source in self.sources(option._parent):
            if source is exclude:
                continue
            if size:
                source._resize(transaction, size, grow_only=exclude is not None)
            elif (exclude is None or source.is_set()) and not source.stage(transaction, None):
                raise _DiscardInvalidValue

    def getter(self, container: Any, key: Any = None) -> Optional[int]:
        """Return the first source length that can be determined."""
        return next((length for _, length in self._source_lengths(container)), None)

    def validate_parsed(self, option: Option, parsed) -> None:
        """Check whether ``option`` was present as required by parse conditions."""
        if parsed.has_member(self.structural_name) and not option.is_allowed():
            raise pp.ParseException(f"Option {self.get_path()} is not allowed for the current configuration")

    def _create_grammar(self, allow_dangerous, *, allow_incomplete=False):
        """Add check for the length"""

        def mark_for_validation(_s, _loc, tokens: Any) -> tuple:
            """Mark parsed length ``tokens`` for deferred validation."""
            return ValidateKey(tokens[0]), tokens[1]

        out = super()._create_grammar(allow_incomplete=allow_incomplete)
        return out.set_parse_action(mark_for_validation)


class NumpyViewDefinition(BaseGeneratedValueDefinition):
    """
    Values described by this description are possibly reshaped views into a large
    "raw data array"

    Parameters
    ----------
    name
      Name of the resulting variable

    data
      The source variable, from which the data are taken

    selector
      The selector, which select the data to be viewed. Any slice
      or simple numpy index is allowed.

    shape
      The data will be reshaped to given shape. The dimension can be given
      either by number, or by names of other container variables. E.g.
      ``('NE', 5)``

    transpose
     Transpose the source data before returning or indexing.
     If reorder is given, this settings has no effect.

    reorder
     Reorder the axes after reshaping. Argument is the array
     of axes order, e.g. (2,0,1) shifts the last axis to be the first.

    transform_key
     Transform function for the keys idnexing the array
     (e.g. the string name can be transformed to a propper numerical index)

    plot
     PlotInfo object that defines how the results are plotted
    """

    _copy_excluded_args = BaseGeneratedValueDefinition._copy_excluded_args + ["transpose"]

    def data_description(self, verbose: Union[bool, str] = False, show_hidden=False, prefix: str = ""):
        if self.shape:
            shape = f"({self.shape})"
        else:
            shape = ""

        out = f"{prefix}{self.name} : view of {self.data}{shape}"
        return out

    @add_to_signature(RealItemDefinition.__init__, prepend=True)
    def __init__(
        self,
        name,
        data,
        selector=slice(None),
        shape=None,
        transpose=False,
        reorder=None,
        transform_key=None,
        *args,
        **kwargs,
    ):
        super().__init__(name, *args, **kwargs)
        self.selector = selector
        self.shape = shape
        self.data = data
        self.transform_key = transform_key
        if reorder:
            self.reorder = reorder
        else:
            self.reorder = transpose

    def determine_shape(self, container: Any) -> tuple:
        """Return the shape of the resulting array, possibly computed using
        properties of the other values in ``container``.

        """

        def get(i):
            if isinstance(i, str):
                return container[i]()
            return i

        return tuple([get(i) for i in self.shape])

    def source(self, container: Any) -> Any:
        """Return the selected source view in ``container``."""
        data = container[self.data]()
        if callable(self.selector):
            out = self.selector(data, container)
        else:
            out = data[self.selector]
        if self.shape:
            out = out.reshape(self.determine_shape(container))
        if self.reorder:
            out = np.transpose(out, axes=self.reorder if self.reorder is not True else None)
        return out

    def getter(self, container: Any, key: Any = None) -> Any:
        """Return the complete view or the item selected by ``key``."""
        out = self.source(container)
        if key is not None:
            if self.transform_key:
                key = self.transform_key(key, container)
            out = out[key]
        return out

    def setter(
        self,
        container: Any,
        value: Any,
        key: Any = slice(None),
    ) -> None:
        """Assign ``value`` at ``key`` in the mutable source view.

        Mutable view writes are deliberately immediate and cannot be rolled
        back.
        """
        if self.transform_key:
            key = self.transform_key(key, container)
        self.source(container)[key] = value

    def copy_value(self, value, all_values=False):
        return copy.copy(value)
