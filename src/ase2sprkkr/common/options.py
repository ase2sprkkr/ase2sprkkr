"""The classes for storing one configuration value."""

from __future__ import annotations

import copy
from contextlib import nullcontext
from enum import Enum
import numpy as np
from typing import Any, List, Optional, Union

from ..common.grammar_types import mixed
from .configuration import Configuration, UnknownMemberPolicy
from .dangerous_values import DangerousValue, DangerousOccurrences
from .configuration_transaction import ConfigurationTransaction
from .warnings import (
    DataValidityError, _DiscardInvalidValue,
    ReportInvalidPolicy,
    RetainInvalidPolicy,
    ValidationResult, conversion_diagnostics,
)


class _OptionState(Enum):
    MISSING = 0


class BaseOption(Configuration):
    """A base placeholder for a leaf element of a grammar file,
    both the a-value-holding ones (:class:`Option`) and
    dummy ones (Dummy)
    """

    def _find_members(self, name, is_option=None, lower_case=True):
        if (self._definition.has_name(name, lower_case) and is_option is not False
                and (self._parent is None or self._parent._resolve_alias(name, self) is self)):
            yield self

    def get_path(self):
        return self._get_path()

    def _as_dict(self, get, *, explicit=False):
        return None

    def stage_clear(
        self,
        transaction: ConfigurationTransaction,
    ) -> bool:
        """Return false because a placeholder has no state to stage."""
        return False


class Dummy(BaseOption):
    def _validate_value(self, why: str) -> bool:
        """Accept validation phase ``why`` because a dummy has no value."""
        return True

    def __repr__(self):
        return f"<DUMMY {self._definition.name}>"


class Option(BaseOption):
    """Class for one option (a configuration value) of SPRKKR - either to
    be used as a part of InputParameters or Potential configuration.
    Usage:

    >>> from ase2sprkkr.sprkkr.calculator import SPRKKR
    >>> calculator = SPRKKR()
    >>> conf = calculator.input_parameters
    >>> conf.ENERGY.ImE = 5.0
    >>> conf.ENERGY.ImE()
    unyt_quantity(5., 'Ry')
    >>> conf.ENERGY.ImE.info
    'Configuration value ImE'
    >>> conf.ENERGY.ImE.help()  # doctest: +ELLIPSIS, +NORMALIZE_WHITESPACE
    Configuration value ImE
    <BLANKLINE>
    ImE : Energy (<Real> [Ry|eV]) ≝ 0.0 Ry (optional)
    >>> conf.ENERGY.ImE.set_dangerous("1J")
    >>> conf.ENERGY.ImE()
    '1J'
    """

    _result = _OptionState.MISSING

    class Change:
        """Original state and finalization of a staged option value."""

        def __init__(self, option: "Option") -> None:
            """Capture the current state and hook of ``option``."""
            self.option = option
            self.hook = option._hook
            self.old_value = option._value
            self.old_result = option._result

        def commit(self) -> Any:
            if self.hook:
                return self.option, self.hook

        def rollback(self) -> None:
            self.option._value = self.old_value
            self.option._result = self.old_result

    class IndexedChange(Change):
        """Rollback state for an in-place indexed value change."""

        def __init__(self, option: "Option", keys) -> None:
            """Capture the selected items and surrounding state of the option."""
            super().__init__(option)
            self.target = option._value
            self.old_items = [(key, copy.deepcopy(self.target[key])) for key in keys]

        def rollback(self) -> None:
            for key, item in self.old_items:
                self.target[key] = item
            super().rollback()

    _NO_KEY = object()

    def __getattr__(self, name):
        try:
            definition = object.__getattribute__(self, "_definition")
        except AttributeError:
            raise AttributeError(name) from None

        index = definition.option_attribute_index(name)
        if index is None:
            raise AttributeError(
                f"{type(self).__name__!s} has no attribute {name!r}"
            )
        return self[index]

    def __setattr__(self, name, value):
        if not name.startswith("_"):
            try:
                definition = object.__getattribute__(self, "_definition")
            except AttributeError:
                pass
            else:
                index = definition.option_attribute_index(name)
                if index is not None:
                    self[index] = value
                    return
        object.__setattr__(self, name, value)

    def __init__(self, definition, container=None, value=None):
        """ "
        Parameters
        ----------
        definition: ValueDefinition
            The value type of the option and its format (in potential and/or task file)

        container:
            The container, that owns the object

        value: mixed
            The value of the option.
        """
        super().__init__(definition, container)
        self._hook = None
        self._definition.enrich(self)
        self._value = value

    def _value_or_default(self, *, for_update=False):
        d = self._definition
        if d.is_generated:
            return d.get_generated(self)
        if self._result is not _OptionState.MISSING:
            return self._result
        if self._value is not None and (for_update or self.is_dangerous() or not self.is_fixed()):
            return self._value
        return d.normalize_default(self.default_value, like=self._value)

    def __call__(self, all_values: bool = False, unpack=True, *, allow_dangerous=True):
        """
        Return the value of the option.

        Parameters
        ----------
        all_values : bool, optional
            For dictionary-like repeated options, return the whole dictionary
            if True, or only the wildcard value (used for unspecified indices)
            if False.
        unpack : bool, optional
            Whether to unwrap dangerous values.
        allow_dangerous : bool, optional
            If False, return None instead of a dangerous value, including a
            collection containing dangerous occurrences. A dictionary's wildcard
            value is checked independently when all_values is False.
            Applies to the effective value (including defaults and results),
            independently of unpack, without revalidating the value.

        Returns
        -------
        Any
            The effective option value, or None if absent or excluded.
        """
        d = self._definition
        value = self._value_or_default()
        if d.is_repeated.is_dict and not all_values:
            if not allow_dangerous and isinstance(value, DangerousValue) and not isinstance(value, DangerousOccurrences):
                return None
            value = DangerousValue.unwrap(value)
            value = value["def"] if value is not None and "def" in value else self.default_value
        if not allow_dangerous and isinstance(value, DangerousValue):
            return None
        return d.unpack_value(value) if unpack else value

    def is_dangerous(self):
        """Return, whether the option is set to a dangerous value, i.e. a value
        that bypass the validation."""
        return isinstance(self._value, DangerousValue)

    def set_dangerous(self, value, index=None):
        """Set the option to a dangerous value - i.e. to a value that bypass the
        type and value checks and enforcing.

        However, the type of such value is still checked by the proper mixed type.
        To completly bypass the check, set the value to an instance of DangerousValue
        class directly.
        """
        r = self._definition.is_repeated.type
        if index is None and r.is_collection(value):
            self.set(self._definition.dangerous_occurrences(value, validate=True))
            return
        value = self._create_dangerous_value(value)
        if index is not None:
            self[index] = value
        else:
            self.set(value)

    def _create_dangerous_value(self, value):
        return DangerousValue(value, self._definition.type_of_dangerous)

    @property
    def default_value(self):
        """Return default value for the option.
        The function is here, and not in the definition, since the default value can be given
        by callable, that accepts the Option as argument. This possibility is used in ase2sprkkr,
        when the default values of some options are generated from the underlined Atoms object
        """
        return self._definition.get_value(self)

    def set(
        self,
        value: Any,
        *,
        unknown: UnknownMemberPolicy = None,
        setup: Optional[bool] = None,
        retain_invalid: Optional[RetainInvalidPolicy] = None,
        report_invalid: Optional[ReportInvalidPolicy] = None,
    ) -> Optional[List[ValidationResult]]:
        """Set a value using independent retention and reporting policies.

        With setup=True, return full setup diagnostics after assignment.
        Completeness errors do not reject the edit; ordinary errors retain
        the usual transaction policy. Return None without setup or when joining
        an outer transaction; its diagnostics are available after it exits.

        ``retain_invalid`` accepts ``"none"``, ``"typed"``, ``"all"`` or ``"adapt"``.
        ``"all"`` stores unconvertible values as :class:`DangerousValue`;
        ``"adapt"`` requests type-specific adaptation before strict validation.
        ``report_invalid`` accepts ``"raise"``, ``"warn"`` or ``"ignore"``.
        ``unknown`` is accepted for the common container/option assignment
        interface; leaf options do not perform member lookup.
        """
        with ConfigurationTransaction.use(
            self, setup=setup, retain_invalid=retain_invalid, report_invalid=report_invalid
        ) as transaction:
            if value is None and not self._definition.is_generated:
                self.stage_clear(transaction)
            else:
                self.stage(
                    transaction, value, unknown=unknown
                )
        return transaction.diagnostics

    def stage(
        self,
        transaction: ConfigurationTransaction,
        value: Any,
        *,
        unknown: UnknownMemberPolicy = None,
        key: Any = _NO_KEY,
        _source: str = "user",
    ) -> bool:
        """Stage ``value`` or indexed ``key`` in ``transaction``.

        Conversion and validation issues are recorded in the validation context owned by
        ``transaction``. ``unknown`` is accepted for compatibility with
        container staging.
        """
        definition = self._definition
        try:
            if definition.is_generated:
                if key is self._NO_KEY:
                    definition.stage_generated(self, transaction, value)
                else:
                    definition.stage_generated(self, transaction, value, key)
                return True
            if key is not self._NO_KEY:
                definition.check_array_access()
                if not definition.is_repeated.is_dict:
                    return self._stage_item(transaction, key, value, explicit=_source == "user")
                updates = definition.is_repeated.dictionary_updates(key, value)
                value = definition.prepare_dictionary(self, updates, transaction.validation, update=True)
            elif _source != "stored" and value is not None:
                value = definition.prepare_value(self, value, transaction.validation, parsed=_source == "parsed")
            if (value is None and _source == "user" and transaction.validation.why == "set"
                    and self._parent is not None):
                with transaction.savepoint(), self._parent._resize_related(self, transaction, 0):
                    self._stage_value(transaction, None)
                return True
            return self._stage_value(transaction, value, explicit=_source == "user")
        except _DiscardInvalidValue:
            return False

    def _stage_value(self, transaction, value, *, explicit=True):
        change = self.Change(self)
        self._value = value
        self.clear_result()
        transaction.push(change, explicit=explicit)
        return True

    def _stage_transfer_to(self, target, transaction):
        """Return whether equivalent occurrences were transferred successfully."""
        if not self.is_set() or self.is_dangerous():
            return False
        from .generated_configuration_definitions import LengthMismatchWarning
        source_repeated = self._definition.is_repeated
        target_repeated = target._definition.is_repeated
        first_only = source_repeated and not target_repeated
        indexed = target_repeated and not source_repeated
        if (first_only and not len(self._value)) or (indexed and target.is_dangerous()):
            return False
        value = self._definition.copy_value(self._value[0] if first_only else self._value,
                                            all_values=bool(source_repeated and target_repeated))
        with transaction.try_stage() as savepoint:
            key = 0 if indexed else target._NO_KEY
            if not target.stage(transaction, value, key=key, _source="equivalent") or not target.is_set():
                raise _DiscardInvalidValue
            if target.is_dangerous() or (target_repeated and target._definition.repeated_count.validate(
                    target, len(target._value), "set")):
                raise _DiscardInvalidValue
            if (not first_only or len(self._value) == 1) and not self.stage(transaction, None, _source="equivalent"):
                raise _DiscardInvalidValue
            changed = savepoint.changed_options()
            related = (option._parent[d.name] for option in changed
                       for d in option._parent._definition._lengths_by_source.get(option.name, ()))
            if any(isinstance(issue, (DataValidityError, LengthMismatchWarning))
                   for option in dict.fromkeys((*changed, *related))
                   for issue in ValidationResult.collect(option._validate, "set")):
                raise _DiscardInvalidValue
            return True
        return False

    def _stage_item(
        self, transaction: ConfigurationTransaction,
        key: Any,
        value: Any,
        *,
        explicit: bool,
    ) -> bool:
        """Stage converted ``value`` at ``key`` in ``transaction``."""
        definition = self._definition
        validation = transaction.validation
        current = self._value_or_default(for_update=True)
        grammar = definition.type
        repeated = definition.is_repeated
        try:
            with conversion_diagnostics(self):
                if repeated:
                    values = () if current is None else DangerousValue.unwrap(current)
                    keys = tuple(repeated.type.assignment_keys(values, key))
                    if not keys:
                        return True
                    converted = definition.prepare_single_value(self, value, validation)
                    if len(keys) == 1 and isinstance(keys[0], (int, np.integer)) and keys[0] >= len(values):
                        size = int(keys[0]) + 1
                        related = (self._parent._resize_related(self, transaction, size)
                                   if self._parent is not None else nullcontext())
                        with transaction.savepoint(), related:
                            self._resize(transaction, size, current, append=(converted,), explicit=explicit)
                        return True
                else:
                    if isinstance(current, DangerousValue) or isinstance(value, DangerousValue):
                        raise DataValidityError("Set the whole option to replace a dangerous value")
                    if current is None:
                        raise DataValidityError("Cannot replace an index of an unset value")
                    if grammar.indexed_updates is None:
                        converted = grammar.value_with_updated_item(current, key, value)
                        validation.retain_converted(definition.validate_converted(self, converted))
                        return self._stage_value(transaction, converted, explicit=explicit)
                    converted = tuple(grammar.indexed_updates(current, key, value))

                target = definition.indexed_repeated_target(current, converted) if repeated else current
                rebuild = target is not current
                in_place = (not rebuild and current is self._value and current is not None
                            and self._result is _OptionState.MISSING
                            and (not isinstance(current, np.ndarray) or current.flags.writeable))
                if not rebuild and not in_place:
                    target = copy.deepcopy(current)
                if repeated:
                    if self._result is not _OptionState.MISSING:
                        grammar.check_array_assignment(target, converted)
                    if rebuild and not isinstance(keys[0], (int, np.integer)):
                        keys = tuple(repeated.type.assignment_keys(target, keys[0]))
                    updates = tuple((index, converted) for index in keys)
                else:
                    updates = converted
                with transaction.savepoint():
                    if in_place:
                        transaction.push(self.IndexedChange(self, (index for index, _ in updates)),
                                         explicit=explicit)
                    for index, item in updates:
                        target[index] = item
                    if not repeated:
                        validation.retain_converted(definition.validate_converted(self, target, updates=updates))
                    if not in_place:
                        return self._stage_value(transaction, definition.assemble(target) if rebuild else target,
                                                 explicit=explicit)
                return True
        except DataValidityError as issue:
            validation.record_error(issue)

    def _resize(self, transaction, size, current=_NO_KEY, *, append=(), grow_only=False, explicit=False):
        """Resize a dense value using prepared appended occurrences, if supplied."""
        d = self._definition
        validation = transaction.validation
        current = self._value_or_default(for_update=True) if current is self._NO_KEY else current
        with conversion_diagnostics(self):
            if d.is_repeated.is_dict or not d.is_repeated and isinstance(current, DangerousValue):
                raise DataValidityError("Set the whole option to replace a non-array or dangerous whole value")
            current = () if current is None else DangerousValue.unwrap(current)
            count = len(current)
            if count == size or grow_only and count > size:
                return True
            if size > count and (issue := d.repeated_count.validate(self, size, "grow")):
                raise issue
            items = list(current[:size])
            default = d.item_default
            for _ in range(size - len(items) - len(append)):
                value = copy.deepcopy(default(self) if callable(default) else default)
                if value is None:
                    raise DataValidityError(f"Cannot resize {self._get_path()}: missing items have no item_default")
                items.append(d.prepare_single_value(self, value, validation) if d.is_repeated
                             else d.type.prepare_item(value))
            items.extend(append)
            value = d.assemble(items)
            if not d.is_repeated:
                value = d.prepare_single_value(self, value, validation, parsed=True)
        return self._stage_value(transaction, value, explicit=explicit)

    def add_hook(self, hook):
        self._hook = hook

    def __setitem__(self, name, value):
        """Assign an indexed value through the common staging path."""
        with ConfigurationTransaction.use(self) as transaction:
            self.stage(transaction, value, key=name)

    def __getitem__(self, name):
        """Get an item of a numbered array. If the Option is not a numbered array, throw an Exception."""
        d = self._definition
        if d.is_generated:
            return d.get_generated(self, name)
        d.check_array_access()
        value = self._value_or_default()
        if not d.is_repeated:
            if isinstance(value, DangerousValue):
                raise TypeError("Cannot index a dangerous whole value")
            return d.type.get_option_index(value, name)
        if not d.is_repeated.is_dict:
            return d.unpack_value(value)[name]

        values = DangerousValue.unwrap(value) or {}

        def item(key):
            key = d.is_repeated.dictionary_key(key)
            if key not in values:
                key = "def"
            return DangerousValue.unwrap(values[key]) if key in values else self.default_value

        if isinstance(name, (list, tuple)):
            return [item(n) for n in name]
        elif isinstance(name, slice):
            stop = name.stop if name.stop is not None else max((i for i in values if i != "def"), default=1) + 1
            return [item(n) for n in range(name.start or 1, stop, name.step or 1)]
        return item(name)

    def __contains__(self, name):
        d = self._definition
        d.check_array_access()
        value = self._value if d.is_repeated.is_dict else self._value_or_default()
        return value is not None and (d.is_repeated or not isinstance(value, DangerousValue)) and name in d.unpack_value(value)

    def get(self, all_values: bool = False, unpack=True, *, allow_dangerous=True):
        """Return the effective option value.

        See Also
        --------
        __call__ : Equivalent getter with the same arguments.
        """
        return self(all_values=all_values, unpack=unpack, allow_dangerous=allow_dangerous)

    @property
    def result(self):
        """Return the result value.

        In some cases, the value of an option have to be translated for the output.
        E.g. the site can be given as site object, but the integer index is
        required in the output.

        In a such case, this property can be utilized: the value of the option is
        retained as is and the transformed value is stored in the result.

        The setter expects canonical storage values, including DangerousOccurrences
        for repeated collections containing dangerous items.
        """
        if self._result is not _OptionState.MISSING:
            if isinstance(self._result, DangerousValue):
                return self._result.value
            return self._result
        return self(all_values=True)

    @result.setter
    def result(self, value):
        self._result = value

    def clear_result(self):
        self._result = _OptionState.MISSING

    def stage_clear(
        self,
        transaction: ConfigurationTransaction,
    ) -> bool:
        """Stage clearing in ``transaction`` without global validation."""
        d = self._definition
        return self.stage(transaction, None) if d.is_generated or d.type.has_value else False

    def _is_changed(self, include_inactive) -> bool:
        return self.value_and_changed()[1]

    def is_being_edited(self) -> bool:
        """Whether this option has a staged change in the active transaction."""
        transaction = ConfigurationTransaction.current(self)
        return transaction is not None and transaction.has_changed(self)

    def is_set(self) -> bool:
        """True, if the value is set (even equal to the default value)"""
        return self._value is not None

    def _written_value(self):
        """
        Returns
        -------
        write value: Any
          The value to be written
        write: bool,
          Whether to write the value or not
        """
        d = self._definition
        if not d.is_stored:
            return None, False

        if not self.is_allowed():
            return None, False
        if not d.write_condition(self):
            return None, False

        if not d.type.has_value:
            return None, True

        if self.is_dangerous():
            return self._value, self._value() is not None

        value = self.result
        missing, _, np = d.type.missing_value()
        if np.__class__ is value.__class__ and np == value:
            return value, False
        if value is None or (not d.is_always_added and self.is_it_the_default_value(value)):
            return value, False
        return value, True

    def is_fixed(self) -> bool:
        """Return effective fixedness for this option."""
        fixed = self._definition.is_fixed
        return bool(fixed(self)) if callable(fixed) else bool(fixed)

    def is_required(self) -> Union[bool, str]:
        """Return effective requiredness for this option."""
        r = self._definition.is_required
        if not r or not self.is_allowed():
            return False
        return r(self) if callable(r) else r

    def _validate_value(self, why: str) -> None:
        """Validate this active option for phase ``why``."""
        d = self._definition

        complete = why in ("setup", "save")
        if (not d.is_generated and d.type.has_value
                and (d.is_validated is None or d.is_validated)
                and (complete or d.is_repeated and not d.repetition_is_block)):
            value = self(unpack=False, all_values=True)
            repeated = d.is_repeated and value is not None
            if repeated:
                value = DangerousValue.unwrap(value)
            if complete:
                items = (value.values() if d.is_repeated.is_dict else value) if repeated else (value,)
                for item in items:
                    if not isinstance(item, DangerousValue):
                        d.validate(self, item, why)
            if repeated:
                issue = d.repeated_count.validate(self, len(value), why)
                if why == "setup" and d.repetition_is_block:
                    issue = ValidationResult.complete(issue)
                ValidationResult.emit(issue)

        d.run_validators(self, why)

    @property
    def name(self):
        return self._definition.name

    def _as_dict(self, get, *, explicit=False):
        if not explicit and not self.is_allowed():
            return None
        return get(self)

    def value_and_changed(self, *, unpack=True):
        """Return value and whether the value was changed.

        With unpack=False, preserve dangerous value wrappers.

        Returns
        -------
        value:mixed
          The value of the options (return all values for 'numbered array')

        changed:bool
          Whether the value is the same as the default value or not
        """
        d = self._definition
        if d.is_generated:
            return self(all_values=True, unpack=unpack), False
        if self.is_fixed() and not self.is_dangerous():
            value = self(all_values=True, unpack=False)
            effective = d.unpack_value(value)
            changed = (bool(d.is_repeated) and self.is_set() and effective is not None
                       and not self.is_it_the_default_value(effective))
            return (effective if unpack else value), changed

        value = self._value
        if DangerousValue.unwrap(value) is not None:
            changed = self.is_dangerous() or not self.is_it_the_default_value(value)
            return (d.unpack_value(value) if unpack else value), changed
        return d.normalize_default(self.default_value), False

    def is_it_the_default_value(self, value):
        """Return, whether the given value is the default value. For
        numbered array, only the wildcard value can be set and this value
        have to be the same as the default."""
        d = self._definition
        if d.is_generated:
            return True

        default = self.default_value
        if d.is_repeated and value is not None:
            if default is None or len(value) != 1:
                return False
            if d.is_repeated.is_dict and "def" not in value:
                return False
            value = value["def" if d.is_repeated.is_dict else 0]
        return d.type.is_the_same_value(value, default)

    def _has_any_value(self, include_inactive):
        return self.result is not None

    def __len__(self):
        return len(self())

    def __iter__(self):
        return iter(self())

    def __bool__(self):
        return True

    def __repr__(self):
        if self._definition.is_generated:
            return f"<Generated value {self._get_path()}>"
        else:
            v = self._value
            o = None

        if o is None and v is None:
            v = self.default_value
            if callable(v):
                v = "fn()"
            if v is not None:
                o = " (default)"

        if v is None:
            if o:
                o = "out" + o
            else:
                o = "out"
            v = ""
        else:
            o = ""
            v = " = " + str(v)
            if len(v) > 20:
                v = f"{v[:10]}...{v[-10:]}"

        type = "(generated)" if self._definition.is_generated else f"of type {self._definition.type}"
        return f"<Option {self._get_path()} {type} with{o} value{v}>"


class CustomOption(Option):
    """An user-added option (configuration value). It can be removed from the section."""

    def remove(self):
        """Remove me from my "parent" section"""
        self._parent.remove_member(self._definition.name)

    @classmethod
    def factory(cls, value_definition, type=mixed):
        """Returns factory function for the given value definition"""

        def create(name, section):
            definition = value_definition(name, type)
            definition.removable = True
            return cls(definition, section)

        create.grammar_type = type
        return create
