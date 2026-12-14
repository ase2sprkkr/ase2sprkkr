from .configuration_definitions import RealItemDefinition, Validator
from .options import Option, _OptionState
from .dangerous_values import DangerousValue, DangerousOccurrences
from .grammar_types import GrammarType, BaseMixed, type_from_type, type_from_value, QString
from .warnings import warnings, DataValidityError, DataValidityWarning, ValidationResult, ValidationContext, _DiscardInvalidValue, _RejectOptionValue, conversion_diagnostics
from .repetition import Repeated
from .decorators import cached_property
from .grammar import as_delimiter
from .misc import values_equal

from collections.abc import Mapping
import builtins
import copy as copy_module
from typing import Iterable, List, Optional, Sequence, Tuple, Union, Dict, Any
import numpy as np
import pyparsing as pp



def _validate_required(
    option: Option, why: str
) -> Optional[DataValidityError]:
    """Validate requiredness of ``option`` for phase ``why``."""
    if why == "set":
        return None
    required = option.is_required()
    if not required or (required == "save" and why != "save"):
        return None
    value = option(unpack=False, all_values=True)
    if value is not None or isinstance(value, DangerousValue):
        return None
    if required is True or required == "save":
        message = f"The value is required for {option._get_path()}, it can't be None"
    else:
        message = required
    return DataValidityError(message, complete_only=True)


def _validate_fixed_default(option: Option, why: str):
    """Check explicit input against an effective fixed default after staging."""
    d = option._definition
    if not option.is_set() or option.is_dangerous() or not option.is_fixed():
        return
    edited = why in ("set", "setup") and option.is_being_edited()
    if why == "set" and not edited:
        return
    fixed = option.default_value
    if not d.matches_fixed_value(option._value, fixed):
        message = f"{option._get_path()} is fixed to {fixed}; explicitly set value {option._value} is ignored."
        if edited:
            return _RejectOptionValue(message, option=option)
        return (DataValidityError if why == "parse" else DataValidityWarning)(message)


def _validate_numbering(
    option: Option, why: str
) -> Optional[DataValidityError]:
    """Validate conditional numbering of ``option`` for phase ``why``."""
    if option._definition.is_repeated.numbering_condition is None:
        return None
    value = option(unpack=False, all_values=True)
    return option._definition.numbering_issue(option, value)


class ValueModifier:
    """If this class is given as a type of a Value, it will modify the definition
    of value somehow. It is responsibile to set the True type of the value"""

    validators = ()


class InheritingValueModifier(ValueModifier):
    """The definition of the value will be inherited from this class as well."""

    _enriching_classes = {}

    def modify_definition(self, definition):
        modifiers = (*definition._modifiers, self)
        base_classes = definition._base_classes or (type(definition),)
        base_classes = (type(self), *base_classes)
        definition.__class__ = self._modified_class(base_classes)
        definition._modifiers = modifiers
        return self.type

    def copy(self, **kwargs: Any) -> Any:
        """Copy a modified definition together with its modifier objects."""
        if isinstance(kwargs.get("type"), ValueModifier):
            raise TypeError("Copying a modified definition may change its underlying grammar type, not its modifier")
        out = super().copy(**kwargs)
        out._modifiers = tuple(
            copy_module.copy(modifier) for modifier in self._modifiers
        )
        modifier_validators = (
            validator
            for modifier in out._modifiers
            for validator in modifier.validators
        )
        out.validators += tuple(
            validator
            for validator in modifier_validators
            if validator not in out.validators
        )
        return out

    @classmethod
    def _modified_class(cls, base_classes: Tuple[type, ...]) -> type:
        """Return the cached dynamic class combining ``base_classes``."""
        modified = cls._enriching_classes.get(base_classes)
        if modified is None:
            modified = type(
                "".join(item.__name__ for item in base_classes),
                base_classes,
                {
                    "__init__": base_classes[-1].__init__,
                    "__reduce_ex__": _reduce_modified_definition,
                    "_base_classes": base_classes,
                },
            )
            cls._enriching_classes[base_classes] = modified
        return modified


def _reduce_modified_definition(
    definition: "ValueDefinition", protocol: int
) -> tuple:
    """Describe ``definition`` for pickle protocol ``protocol``."""
    state = definition.__dict__.copy()
    modifiers = state.pop("_modifiers")
    return (
        _rebuild_modified_definition,
        (definition._base_classes, modifiers),
        state,
    )


def _rebuild_modified_definition(
    base_classes: Tuple[type, ...], modifiers: Sequence[ValueModifier]
) -> "ValueDefinition":
    """Reapply ``base_classes`` and ``modifiers`` before restoring state."""
    definition_class = base_classes[-1]
    instance = definition_class.__new__(definition_class)
    instance.__class__ = InheritingValueModifier._modified_class(base_classes)
    instance._modifiers = modifiers
    return instance


class _CanonicalDefault:
    """A default already converted by the definition being copied."""

    def __init__(self, value):
        self.value = value


class ValueDefinition(RealItemDefinition):
    _modifiers = ()
    _base_classes = None

    result_class = Option
    type_of_dangerous: Optional[BaseMixed] = None
    """Mixed grammar for dangerous values, or None without a native fallback grammar."""
    delimiter = pp.Empty().set_name("")
    intrinsic_validators = RealItemDefinition.intrinsic_validators + (
        _validate_required,
        _validate_numbering,
        _validate_fixed_default,
    )

    name_in_grammar = None
    is_generated = False

    def _resolve_is_optional(self, is_optional):
        if is_optional is None:
            return self.is_required is False
        return is_optional
    is_validated = None  # default is is_generated

    item_type = "value"

    value_mapping = None

    def __init__(
        self,
        name,
        type=None,
        default_value=None,
        written_name=None,
        fixed_value=None,
        result_is_visible=False,
        info=None,
        description=None,
        is_stored=None,
        is_hidden=False,
        is_optional=None,
        is_required=None,
        is_expert=False,
        experimental=False,
        is_repeated: Union[bool, str, RealItemDefinition.Repeated] = False,
        repeated_delimiter=None,
        repeated_count=None,
        is_always_added: bool = None,
        name_in_grammar=None,
        name_format=None,
        expert=None,
        write_condition=None,
        condition=None,
        warning_condition=None,
        validators: Optional[Union[Validator, Iterable[Validator]]] = (),
        result_class=None,
        delimiter=None,
        delimiter_grammar=None,
        indent=None,
        value_mapping=None,
        item_default=None,
        is_fixed=False,
        structural_name=None,
    ):
        """
        Definition of a configuration value.

        Parameters
        ----------
        name: str or tuple of str
          Public name of the configuration value, followed by any alternative names.

        type: Optional[GrammarType|mixed]
          Configuration value data type.
          If it is set to anyting what is not derived from GrammarType, the given value is used as the default value
          and the data type is derived from it.
          If it is None, the default value have to be set using ``expert`` parameter.

        default: mixed
          Default value for the configuration option.
          Can accept callable (with option instance as an argument) - then the value will be determined
          at 'runtime' (possibly according to the other values of the section)

        structural_name: str or None
          Unique identity within the parent, used in structural references and paths.
          Defaults to name.

        written_name: str or None
          Native input file name. Defaults to name.

        fixed_value: mixed
          If it is given, this option have a fixed_value value (provided by this parameter),
          that can not be changed by an user.
          A callable (receiving the Option) defines a computed, read-only value.
          Explicit native input is checked after the other options are parsed.
          Providing fixed_value also sets is_fixed to True.

        is_fixed: bool or callable
          Whether the default value is fixed. A callback receives the runtime Option.
          A conflicting assignment is invalid. If a change elsewhere makes an
          existing explicit value conflict, it is retained but ignored, with a warning.

        result_is_visible: bool
          If True, the result (see the result property of :class:`Option`) assigned to the
          option is visible if the value is get as its default value - in this mode the result
          can be used as a kind of default value, specific for given configuration object.

          If False, the result is visible to the user just using the result property
          and it should be some transformation of the value of the object (e.g.
          relative path of the given absolute path, id of assigned object etc.)

        is_stored: bool
          If True, the value is readed/writed from the output file.
          If None, inherit the definition class default (normally True,
          False for non-stored generated definitions).

        is_optional: bool or callable or None
          If True, the value may be omitted from the input. A callable
          receives the runtime Option and is evaluated after parsing, when
          the entire configuration is available. During grammar construction
          callable optionality is treated as optional. None uses the definition
          class's default (normally optional if is_required is False).

        is_required: bool or callable or str
          Required options must have a value when parsing, setting up or saving
          (however, a required option can still be optional in the grammar if it
          has a default value). Requiredness is not checked during editing,
          regardless of whether it is a constant or a callable.
          If required = None, it is set to True if both the conditions are met:

           * the value is neither generated nor expert
           * the optional is not True and the option has not a default_value

          If required is str, it means the same as True, the string will be
          used as error message.

          If it is callable, it is evaluated on demand with the Option as its
          argument. The runtime section is available as ``option._parent``.

        is_hidden: bool
          The value is hidden from the user (no container.name access to the value).

        experimental: bool
          Mark an experimental value in the metadata and help text.

        is_expert: Union[bool,mixed]
          Expert values are somewhat hidden (e.g. listed at end) from the user.
          Expert values are not exported to the result, if they are set to the
          default value.

        is_repeated
          Whether the value can apper more than once in the output. The result
          can be then (dense) array or (sparse) dict,
          see :class:`ValueDefinition.Repeated`.

        repeated_delimiter: string
            The delimiter used between repeated instances of self, if not repeated_with_name

        repeated_count: string or int or callable
            The number of repetitions. If string, the repetition is given from the parsed value at that exact
            path; ``..`` selects the parent section (for example ``..NPAN``). If callable, the function is called
            on the values of the local options named by its parameters.

        repeated_with_name: bool
            If True, the whole value-name pair is repeated


        is_always_added
          If False, add the value, only if its value is not the default value.
          Default None means False for expert values, True for the others.

        validators: callable or iterable of callables
          Semantic validators receiving the option, its runtime section and
          validation reason.

        name_in_grammar: bool or None
          The value in the conf file is prefixed by <name><name_value_delimiter>
          If None, the default type value (type.name_in_grammar) is used

        name_format: str or None
          The way how the name is written

        expert: Optional[mixed]
          If not None, set ``is_expert`` to True, ``default_value`` to the given value and
          ``required`` to False. Note, that also ``type`` can be determined from such given
          ``default_value``.

        write_condition
           If defined, write the value, only if write_condition(the option) is True.

        condition
           Optional runtime predicate ``condition(option)``; structural conditions
           can additionally provide ``prepare_grammar(definition, grammar)``.

        result_class
           Redefine the class that holds data for this option/section

        delimiter
           If not None, use the specified name_value_delimiter instead of common one

        item_default
           Fill value for each newly created element (literal or callback taking Option).

        value_mapping
           The set value is transformed by given callback before validation and/or writing
        """
        if value_mapping:
            self.value_mapping = value_mapping
        self.result_is_visible = result_is_visible

        if expert is not None:
            if type is None:
                type = expert
            else:
                default_value = expert
            is_expert = True
            is_required = False
        elif type is None:
            raise TypeError("The data-type of the configuration value is required.")

        self.is_expert = is_expert
        self._is_always_added = is_always_added
        self._name_in_grammar = name_in_grammar

        self.is_stored = self.__class__.is_stored if is_stored is None else is_stored

        self.is_fixed = is_fixed if callable(is_fixed) else bool(is_fixed)
        if fixed_value is not None:
            self.is_fixed = True
            default_value = fixed_value

        modifier = type if isinstance(type, ValueModifier) else None
        if modifier:
            type = modifier.modify_definition(self)

        if default_value is None and not isinstance(type, (GrammarType, builtins.type)):
            self.type = type_from_value(type, type_map=self.type_from_type_map)
            default_value = None if isinstance(type, dict) else self.type.convert(type)
        else:
            self.type = type_from_type(type, type_map=self.type_from_type_map)
            if default_value is not None and not callable(default_value) and not isinstance(default_value, _CanonicalDefault):
                default_value = self.type.convert(default_value)

        if isinstance(default_value, _CanonicalDefault):
            default_value = default_value.value
        elif default_value is None:
            default_value = self.type.default_value

        self._default_value = default_value
        self.item_default = item_default

        assert isinstance(self.type, GrammarType), (
            "grammar_type (sprkkr.common.grammar_types.GrammarType descendat) required as a value type"
        )
        self.type.used_in_definition(self)

        if is_required is None:
            is_required = (
                not self.is_generated and not is_expert and not is_optional and default_value is None
            )
        self.is_required = is_required

        super().__init__(
            name=name,
            written_name=written_name,
            structural_name=structural_name,
            is_optional=is_optional,
            is_hidden=is_hidden,
            is_expert=is_expert,
            experimental=experimental,
            name_in_grammar=name_in_grammar,
            info=info,
            description=description,
            name_format=name_format,
            write_condition=write_condition,
            condition=condition,
            warning_condition=warning_condition,
            validators=validators,
            result_class=result_class,
            is_repeated=is_repeated,
            repeated_delimiter=repeated_delimiter,
            repeated_count=repeated_count,
            repeated_with_name=True,
            indent=indent
        )
        if modifier:
            self.validators += modifier.validators

        if delimiter is not None:
            self.delimiter = as_delimiter(
                delimiter if delimiter_grammar is None else delimiter_grammar,
                None if delimiter_grammar is None else delimiter,
            )

    configuration_type_name = "OPTION"

    default_repeated_type = Repeated.ARRAY

    type_from_type_map = {}
    """ Redefine this in descendants, if you need to create different types that the defaults to be
  'guessed' from the default values """

    @property
    def name_in_grammar(self):
        declared = self.__dict__.get("_name_in_grammar", self.__dict__.get("name_in_grammar"))
        return self.type.name_in_grammar if declared is None else declared

    @name_in_grammar.setter
    def name_in_grammar(self, value):
        self._name_in_grammar = value

    @property
    def is_always_added(self):
        declared = self.__dict__.get("_is_always_added", self.__dict__.get("is_always_added"))
        return not self.is_expert if declared is None else declared

    @is_always_added.setter
    def is_always_added(self, value):
        self._is_always_added = value

    @property
    def default_value(self):
        defval = self._default_value
        if self.result_is_visible:
            return lambda o: (o._result if o._result is not _OptionState.MISSING
                              else defval(o) if callable(defval) else defval)
        return defval

    @default_value.setter
    def default_value(self, val):
        """Convert a new default without changing the definition's presence contract."""
        self._default_value = self.type.convert(val) if val is not None and not callable(val) else val

    @property
    def fixed_value(self):
        """The unconditionally fixed default, or None."""
        return self._default_value if self.is_fixed is True else None

    @fixed_value.setter
    def fixed_value(self, value):
        """Fix the value; None keeps the default but unfixes it.

        Change definitions before building their grammar or using their runtime
        objects. Existing grammars and objects are not rebuilt automatically.
        """
        if self.is_generated:
            raise ValueError("Cannot fix an independently generated value")

        if value is not None:
            self.default_value = value
        self.is_fixed = value is not None

    def matches_fixed_value(self, value, fixed):
        """Compare a stored value with the fixed value of each occurrence."""
        if not self.is_repeated or value is None or fixed is None:
            return values_equal(value, fixed)
        items = value.values() if self.is_repeated.is_dict else value
        return all(values_equal(item, fixed) for item in items)

    def normalize_default(self, value, *, like=None):
        """Normalize a single default occurrence, preserving existing keys/count when fixed."""
        if value is None or not self.is_repeated:
            return value
        self.check_occurrence(value)
        if like is not None:
            if self.matches_fixed_value(like, value):
                return like
            return self.assemble(self.is_repeated.type.map(like, lambda _: self.copy_value(value)))
        if self.is_repeated.is_dict:
            return self.assemble({"def": value}) if self.is_repeated.is_numbered.has_default else None
        return self.assemble([value])

    def check_occurrence(self, value):
        """Check storage of one canonical repeated occurrence."""
        if self.is_repeated.type is Repeated.Type.ARRAY and not isinstance(value, DangerousValue):
            self.type.check_array_item(value)

    def assemble(self, values):
        """Assemble prepared collection items according to the definition."""
        r = self.is_repeated.type
        if not r:
            return self.type.assemble(values)
        values = values if r is Repeated.Type.DICT else list(values)
        if any(isinstance(v, DangerousValue) for v in
               (values.values() if r is Repeated.Type.DICT else values)):
            return DangerousOccurrences(values, validate=False)
        return self.type.array_from_values(values) if r is Repeated.Type.ARRAY else values

    def indexed_repeated_target(self, current, item):
        """Use a temporary list when the repeated representation must be rebuilt."""
        if isinstance(current, DangerousOccurrences) or isinstance(item, DangerousValue):
            return list(DangerousValue.unwrap(current))
        return current

    def dangerous_occurrences(self, values, value_type=None, validate=False):
        """Mark every supplied occurrence dangerous, preserving explicit write types."""
        value_type = value_type or self.type_of_dangerous
        return self.is_repeated.type.map(values, lambda v:
            v if isinstance(v, DangerousValue) else DangerousValue(v, value_type, validate))

    def allow_duplication(self):
        """Can be the item repeated in the output file"""
        return self.is_repeated and not self.is_repeated.is_numbered

    @property
    def is_independent_on_the_predecessor(self):
        """Some value have to be positioned just after their predecessor
        in the output.
        """
        return self.name_in_grammar or self.type.is_independent_on_the_predecessor

    def enrich(self, option):
        """The Option can be enriched by the definition, e.g. the docsting can be extended."""
        self.type.enrich(option)

    def option_attribute_index(self, name):
        """Return the named value index exposed as ``option.<name>``."""
        return self.type.option_attribute_index(name)

    def data_description(self, verbose: Union[bool, str] = False, show_hidden=False, prefix: str = ""):
        """
        Return the description of the contained data type and their type.

        Parameters
        ----------
        verbose
          If ``False``, return only one-line string with a basic info.
          If ``True``, return more detailed informations.
          'verbose' means here the same thing as True

        show_hidden
          If `False``, do not show hidden members... which has no meaning for Values.

        prefix
          The string, with with each line will begin (commonly the spaces for the indentation).
        """
        out = f"{prefix}{self.name} : {self.type}"
        if callable(self.default_value):
            value = getattr(self.default_value, "__doc__", "<function>")
        else:
            value = self.get_value()
        if value is not None:
            out += f" ≝ {value}"

        flags = []
        if callable(self.is_optional):
            flags.append("conditionally optional")
        elif self.is_optional:
            flags.append("optional")
        if self.is_hidden:
            flags.append("hidden")
        if self.is_expert:
            flags.append("expert")
        if self.experimental:
            flags.append("experimental")
        if self.is_expert == self.is_always_added:
            flags.append("always add" if self.is_expert else "add non-default")
        if self.is_repeated:
            flags.append("array")
        if callable(self.is_fixed):
            flags.append("conditionally read_only")
        elif self.is_fixed:
            flags.append("read_only")
        if flags:
            flags = ", ".join(flags)
            out += f"  ({flags})"

        if verbose:
            add = self.additional_data_description(prefix=prefix + self._description_indentation)
            if add:
                out += "\n"
                out += add
        return out

    def additional_data_description(self, verbose=False, show_hidden=False, prefix: str = "") -> str:
        """Return the additional runtime-documentation for the configuration value.
        E.g. return the possible choices for the value, etc...

        Parameters
        ----------
        verbose
          This parameter has no effect here. See :meth:`RealItemDefinition.data_description` for its explanation.

        show_hidden
          This parameter has no effect here. See :meth:`RealItemDefinition.data_description` for its explanation.

        prefix
          Prefix for the indentation of the description.

        Returns
        -------
        additional_data_description

          An additional description of the values accepted by this configuration option, retrieved from the documentation type.
        """
        return self.type.additional_description(prefix)

    def added_to_parent(self, parent):
        """Attach this definition to its parent."""
        super().added_to_parent(parent)
        self.type.added_to_parent(parent)

    @property
    def _static_fixed(self):
        return self.is_fixed is True and not callable(self._default_value)

    def validate(self, opt, value, why="set", updates=None):
        try:
            if value is None:
                return True
            if self.value_mapping:
                value = self.value_mapping(opt, value)
            if updates is not None and not self.value_mapping:
                self.type.validate_indexed(value, updates, why=why, option=opt)
            else:
                self.type.validate(value, why=why, option=opt)
        except ValueError as e:
            warnings.warn(DataValidityError(str(e), path=opt._get_path(),
                                            complete_only=why == "setup"), stacklevel=2)

    def numbering_issue(
        self, opt: Option, value: Any
    ) -> Optional[DataValidityError]:
        """Return an error for invalid conditional numbering, if any."""
        repeated = self.is_repeated
        if repeated.numbering_condition is None or value is None or repeated.numbering_for(opt):
            return None
        value = DangerousValue.unwrap(value)
        try:
            length = len(value)
        except TypeError:
            return None
        if length <= 1:
            return None
        message = (
            f"{opt._get_path()} is unnumbered for the current configuration "
            f"and therefore can contain only one value; got {length}"
        )
        return DataValidityError(message)

    def convert_value(self, opt: Option, value: Any) -> Any:
        with conversion_diagnostics(opt):
            return self.type.convert(value)

    def validate_converted(
        self, opt: Option, value: Any, why: str = "set", updates=None
    ) -> List[ValidationResult]:
        """Validate a converted value, optionally using its changed indices."""
        return ValidationResult.collect(self.validate, opt, value, why, updates)

    def prepare_value(self, option, value, validation, *, parsed=False):
        """Prepare a whole value, preserving canonical parsed occurrences."""
        r = self.is_repeated
        if not r:
            return self.prepare_single_value(option, value, validation, parsed=parsed)
        if isinstance(value, DangerousValue) and r.type.is_collection(value()):
            items = value() if isinstance(value, DangerousOccurrences) else self.dangerous_occurrences(
                value(), value.value_type)
            return self.prepare_dictionary(option, items, validation) if r.is_dict else self.assemble(items)
        if r.is_dict:
            update = not isinstance(value, Mapping)
            return self.prepare_dictionary(option, {"def": value} if update else value,
                                           validation, update=update, parsed=parsed)
        if isinstance(value, Mapping):
            raise ValueError('Mapping not allowed in Array-like repeated options')
        if (r.type is Repeated.Type.ARRAY and validation.retain_invalid != "adapt"
                and self.type.can_reuse_array(value)):
            for item in value:
                validation.retain_converted(self.validate_converted(option, item))
            return value
        try:
            values = (value,) if isinstance(value, (str, bytes)) else iter(value)
        except TypeError:
            values = (value,)
        return self.assemble(self.prepare_single_value(option, item, validation, parsed=parsed)
                             for item in values)

    def prepare_dictionary(self, option, entries, validation, *, update=False, parsed=False):
        """Prepare a complete dictionary or update its supplied indices atomically."""
        converted = dict(DangerousValue.unwrap(option._value_or_default(for_update=True)) or {}) if update else {}
        rejected = False
        for key, value in entries.items():
            key = self.is_repeated.dictionary_key(key)
            if update and value is None:
                converted.pop(key, None)
                continue
            try:
                converted[key] = self.prepare_single_value(option, value, validation, parsed=parsed)
            except _DiscardInvalidValue:
                rejected = True
        if rejected:
            raise _DiscardInvalidValue
        return self.assemble(converted) if converted or not update else None

    def prepare_single_value(
        self,
        option: Option,
        value: Any,
        validation: ValidationContext,
        *,
        parsed: bool = False,
    ) -> Any:
        """Prepare one complete occurrence for storage."""
        if isinstance(value, DangerousValue):
            return value
        try:
            if not parsed and validation.retain_invalid == "adapt":
                with conversion_diagnostics(option):
                    value = self.type.adapt(value)
            converted = value if parsed else self.convert_value(option, value)
        except DataValidityError as issue:
            validation.record_error(issue, retain=validation.retain_all)
            return DangerousValue(value, self.type_of_dangerous, validate=False)

        invalid = validation.retain_converted(self.validate_converted(option, converted))
        try:
            self.check_occurrence(converted)
        except (ValueError, TypeError, OverflowError) as error:
            if not invalid:
                validation.record_error(DataValidityError(str(error), path=option._get_path()),
                                        retain=validation.retain_all)
            return DangerousValue(converted, self.type if invalid else self.type_of_dangerous, False)
        return converted

    def convert_and_validate(
        self, opt: Option, value: Any, why: str = "set"
    ) -> Any:
        """Strictly prepare a value, preserving explicitly dangerous values."""
        if isinstance(value, DangerousValue):
            return value
        value = self.convert_value(opt, value)
        ValidationResult.report(self.validate_converted(opt, value, why))
        return value

    @property
    def value_name_format(self):
        return self.name_format

    @value_name_format.setter
    def value_name_format(self, value):
        self.name_format = value

    def __str__(self):
        out = "<{}: {}>".format(self.name, str(self.type))
        try:
            val = self.get_value()
        except Exception:
            val = "<ERRORNEOUS VALUE>"
        if val is not None:
            out += "={}".format(val)
        return out

    def __repr__(self):
        return str(self)

    def _grammar_of_value(self, delimiter, allow_dangerous=False, *, named=False):
        """Return grammar for the (possible optional) value pair"""
        type = self.type
        # Grammar hooks can use the value to construct the following syntax.
        body = type.grammar(self.name, defer_validation=named and not self.grammar_hooks)

        if self._static_fixed:

            def check_fixed(s, loc, x, body=body):
                if values_equal(x[0], self._default_value):
                    return x
                message = "The value of {} is {} and it should be {}".format(self.name, x[0], self._default_value)
                raise pp.ParseException(s, loc, message, body)

            body = body.copy().add_parse_action(check_fixed)

        if allow_dangerous and self.type_of_dangerous is not None:
            danger = pp.Forward()
            danger << self.type_of_dangerous.grammar(self.name + "_dangerous")
            danger.add_parse_action(lambda _s, _loc, x: DangerousValue(x[0], self.type_of_dangerous, False))
            body = body ^ danger

        if delimiter:
            body = copy_module.deepcopy(delimiter) + body

        optional, df, _ = type.missing_value()
        if optional:
            body = pp.Optional(body).set_parse_action(lambda _s, _loc, x: x or df)
        return body

    @property
    def _grammar(self):
        if not self.is_stored:
            return None
        return self._hooked_grammar

    def _create_grammar(
        self, allow_dangerous=False, name_in_grammar=None,
        name_value_delimiter=None, *, allow_incomplete=False
    ):
        """Return a grammar for the name-value pair"""
        # Only a standalone unnamed item in unordered syntax must identify
        # itself by its value grammar. A group has already matched its names.
        if (name_in_grammar is None and not self.name_in_grammar
                and self.type.is_independent_on_the_predecessor
                and self._parent is not None and not self._parent.force_order):
            allow_dangerous = False
        name_in_grammar = self.name_in_grammar if name_in_grammar is None else name_in_grammar
        if name_value_delimiter is True or (name_value_delimiter is None and name_in_grammar):
            name_value_delimiter = self.delimiter
        body = self._grammar_of_value(name_value_delimiter, allow_dangerous, named=name_in_grammar)

        if name_in_grammar:
            nbody = self.formated_name.strip()
        else:
            nbody = ""

        if not self.type.missing_value()[0]:
            if nbody:
                nbody += str(name_value_delimiter) or " "
            nbody += self.type.grammar_name()

        out = self._tuple_with_my_name(body, has_value=self.type.has_value, name_in_grammar=name_in_grammar)
        out.set_name(nbody)
        return out

    def get_value(self, option=None):
        """Return the default or fixed value of this option.

        The function can accept the Option (which of the definition is): if the default value is given by callable,
        this argument is passed to it. (E.g. to set the default value using some properties obtained from the
        configuration objects.
        """
        if self.result_is_visible and option is not None and option._result is not _OptionState.MISSING:
            value = option._result
            return self.type.convert(value) if value is not None else None
        value = self._default_value
        if callable(value):
            value = value(option)
            return self.type.convert(value) if value is not None else None
        return value

    def _save_to_file(self, file, option, name_in_grammar=None, delimiter=""):
        value, write = option._written_value()
        if write:
            return self.write(file, option, value, name_in_grammar, delimiter=delimiter)
        else:
            return

    def write(self, file, option, value, name_in_grammar=None, delimiter=""):
        """
        Write the option to the open file

        Parameters
        ----------
        file
         The file to write to.

        value
         The value to write. It can be instance of DangerousValue, in such case
         It's own type is used to write the value.
        """
        if name_in_grammar is None:
            name_in_grammar = self.name_in_grammar

        if self.is_repeated.numbering_condition is not None:
            if option is None:
                raise ValueError("Writing a NUMBERED_IF value requires its runtime Option")
            issue = self.numbering_issue(option, value)
            if issue:
                raise issue

        def write(name, value):
            if name_in_grammar:
                if delimiter:
                    file.write(str(delimiter))
                self.write_name(file, name)
                self.write_value(file, option, value, str(self.delimiter))
                return True
            else:
                if delimiter:
                    deli = str(delimiter) + self.prefix
                else:
                    deli = self.prefix
                return self.write_value(file, option, value, deli)

        name = self.formated_name
        if self.is_repeated:
            value = DangerousValue.unwrap(value)
            nmb = self.is_repeated.numbering_for(option)
            if self.is_repeated.is_dict:
                written = ((name + ("" if nmb.has_default and i == "def" else str(i)), v)
                           for i, v in value.items())
            else:
                written = ((name + (str(i) if nmb else ""), v) for i, v in enumerate(value, 1))
            out = False
            for mname, val in written:
                if write(mname, val):
                    delimiter = self._parent.delimiter
                    out = True
            return out
        else:
            return write(name, value)

    def write_value(self, file, option, value, delimiter=""):
        """Write given value and a given delimiter before the value to a file"""
        dangerous = isinstance(value, DangerousValue)
        if dangerous:
            type = value.value_type
            if type is None:
                mixed_type = self.type_of_dangerous
                type = mixed_type.string_type if mixed_type is not None else QString.I
            value = value()

        else:
            type = self.type

        if type.has_value:
            if value is None and not dangerous:
                value = self.get_value()
            if value is None:
                return False
            missing, df, _ = type.missing_value()
            try:
                write_value = not (missing and df == value)
            except TypeError:  # unyt fix
                write_value = True
        else:
            value = None
            write_value = True

        if write_value:
            file.write(str(delimiter))
            if self.value_mapping:
                value = self.value_mapping(option, value)
            type.write(file, value)
            return True
        else:
            return False

    def write_name(self, file, name, delimiter=""):
        file.write(str(delimiter) + self.prefix)
        file.write(name)

    def remove(self, name):
        del self.section[name]
        return self

    def _generic_info(self):
        return f"Configuration value {self.name}"

    def _get_init_args_for_copy(self, **kwargs) -> Dict[str, Any]:
        """
        Compute the values for creating the copy.

        Returns
        -------
        copy: Dict
           The returning dictionary has this structure:
           { name of the argument of the __init__ function : name of the object attribute }
        """
        out = super()._get_init_args_for_copy(**kwargs)
        if "type" in out and "type" not in kwargs:
            out["type"] = self.type.copy()
        if "default_value" in out and not kwargs.keys() & {"type", "default_value", "expert"}:
            value = out["default_value"]
            if not callable(value):
                out["default_value"] = _CanonicalDefault(self.type.copy_value(value) if value is not None else None)
        if "fixed_value" in kwargs and kwargs["fixed_value"] is None and "is_fixed" not in kwargs:
            out["is_fixed"] = False
        if "delimiter" not in kwargs and "delimiter" in self.__dict__:
            out["delimiter"] = self.delimiter
        if "item_default" in out and "item_default" not in kwargs and not callable(out["item_default"]):
            out["item_default"] = copy_module.deepcopy(out["item_default"])
        return out

    _copy_excluded_args = RealItemDefinition._copy_excluded_args + [
        "fixed_value",
        "delimiter",
        "delimiter_grammar",
    ]

    def copy_value(self, value, all_values=False):
        """Copy an occurrence, or the whole repeated value with all_values=True."""
        if isinstance(value, DangerousOccurrences) or all_values and self.is_repeated and value is not None:
            if isinstance(value, np.ndarray) and not value.dtype.hasobject:
                return value.copy()
            return self.assemble(self.is_repeated.type.map(DangerousValue.unwrap(value), self.copy_value))
        if isinstance(value, DangerousValue):
            return DangerousValue(copy_module.deepcopy(value()), value.value_type, False)
        return self.type.copy_value(value)

    def check_array_access(self):
        """Check, whether the option is array type (or repeated) and thus it can be accessed as array using []"""
        if not self.is_repeated and not self.type.array_access:
            raise TypeError("It is not allowed to access {self.get_path()} as array")
