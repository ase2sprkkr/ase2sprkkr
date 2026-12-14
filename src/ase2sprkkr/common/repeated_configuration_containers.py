from __future__ import annotations

import re

from .configuration_containers import BaseConfigurationContainer
from .configuration import Configuration, UnknownMemberPolicy
from typing import Any, Callable, Iterable, Iterator, List, Mapping, Optional, Union
from .warnings import (
    DataValidityError,
    ReportInvalidPolicy,
    RetainInvalidPolicy,
    ValidationReason,
    ValidationResult,
)
from .configuration_definitions import BaseDefinition
from .configuration_transaction import ConfigurationTransaction
import numpy as np


class RepeatedConfigurationContainer(BaseConfigurationContainer):
    """A container for configuration (problem-definition) options and/or sections.

    Options in the configuration (problem-definition) files are grouped to
    sections, sections are then grouped in a configuration file object.
    This is a base class for these containers.
    """

    class ContentsChange:
        """Original structure of a staged repeated section."""

        def __init__(
            self,
            section: "RepeatedConfigurationContainer",
            proposed: "RepeatedConfigurationContainer",
        ) -> None:
            """Capture ``section`` before installing ``proposed`` children."""
            self.section = section
            self.old_values = section._values
            self.old_parents = tuple(
                (child, child._parent) for child in proposed._raw_values()
            )

        def commit(self) -> None:
            pass

        def rollback(self) -> None:
            section = self.section
            section._values = self.old_values
            for child, parent in self.old_parents:
                child._parent = parent
            for child in section._raw_values():
                child._parent = section

    def __init__(self, definition, container=None):
        """Create the container and its members, according to the definition"""
        super().__init__(definition, container)
        """
        The members of the container, in a form of ``{obj.structural_name : obj}``
        """
        self._values = [] if self._definition.is_repeated == BaseDefinition.Repeated.LIST_SECTION else {}

    def __getitem__(self, name):
        """
        The members of the container are accesible using ``container["member name"]`` notation.
        """
        return self._values[name]

    def __len__(self):
        return len(self._values)

    def __bool__(self):
        return True

    def _add(self, id=None):
        """Create one repeated item without applying public API restrictions."""
        out = self._definition.create_object(self, repeated=False)
        if (id is None) != (self._definition.is_repeated == BaseDefinition.Repeated.LIST_SECTION):
            raise ValueError("Non-none Id for repeated list is allowedonly for dict-like repeated containers")
        if self._definition.is_repeated == BaseDefinition.Repeated.LIST_SECTION:
            self._values.append(out)
        else:
            self._values[id] = out
        return out

    def add(self, id=None):
        return self._add(id)

    def _raw_items(self):
        """Return physically stored items, independent of public collection views."""
        if self._definition.is_repeated == BaseDefinition.Repeated.LIST_SECTION:
            return enumerate(self._values)
        return self._values.items()

    def _key_of(self, child):
        """Return the stored key of an occurrence, by identity."""
        return next((key for key, item in self._raw_items() if item is child), "?")

    def _raw_values(self):
        """Return physically stored values, independent of public collection views."""
        if self._definition.is_repeated == BaseDefinition.Repeated.LIST_SECTION:
            return self._values
        return self._values.values()

    def __contains__(self, name):
        """The check for existence of a member with the given name."""
        if self._definition.is_repeated == BaseDefinition.Repeated.LIST_SECTION:
            ln = len(self._values)
            return isinstance(name, int) and -ln <= name < ln
        return name in self._values

    def _member_key(self, name):
        """Convert a path component to an index or stored dictionary key."""
        if self._definition.is_repeated == BaseDefinition.Repeated.LIST_SECTION:
            try:
                return int(name)
            except (TypeError, ValueError):
                return name
        try:
            if name in self._values:
                return name
        except TypeError:
            pass
        if isinstance(name, str):
            try:
                return int(name)
            except ValueError:
                pass
        return name

    def _get_members(
        self,
        name: Any,
        unknown: UnknownMemberPolicy,
        is_option: Optional[bool],
        lower_case: bool,
        *,
        accept: Optional[Callable[[Configuration], bool]],
    ) -> Iterator[Configuration]:
        """Return the repeated item selected by its index or key."""
        child_name = None
        if isinstance(name, str):
            if name.startswith("["):
                name = re.sub(r"^\[([^]]+)\](?=\.|$)", r"\1", name)
            if "." in name:
                name, child_name = name.split(".", 1)
        try:
            member = self._values[self._member_key(name)]
        except (IndexError, KeyError, TypeError):
            return

        if child_name is not None:
            if not member._definition.is_option:
                yield from member.get_members(
                    child_name,
                    unknown,
                    is_option,
                    lower_case,
                    accept=accept,
                )
            return

        if (
            (is_option is None or member._definition.is_option is is_option)
            and (accept is None or accept(member))
        ):
            yield member

    def _find_members(self, name, is_option=None, lower=False):
        for item in self.values():
            yield from item._find_members(name, is_option, lower)

    def stage_clear(
        self,
        transaction: ConfigurationTransaction,
    ) -> bool:
        """Stage an empty collection in ``transaction``."""
        empty = (
            []
            if self._definition.is_repeated
            == BaseDefinition.Repeated.LIST_SECTION
            else {}
        )
        return self.stage(transaction, empty)

    def get(self, name=None, unknown="find"):
        """
        Get the value, either of self or of a child of a given name.

        Parameters
        ----------
        name: None or str
          If None, return contained values as a dictionary.
          Otherwise, return the value of the member with a given name.

        unknown: str or None
          If unknown == 'find' and there is no member with a given name,
          try to find the first such in descendant conainers.

        Return
        ------
        value: mixed
        """

        if name is None:
            return self.as_dict()
        if "." in name:
            section, name = name.split(".", 1)
            return self._values[section].get(name)
        try:
            val = self._values[name]
        except (IndexError, KeyError, TypeError):
            raise KeyError(f"No {name} member of {self}") from None
        return val.get()

    def set(
        self,
        values: Optional[Union[Mapping[Any, Any], Iterable[Any], str]] = None,
        value: Any = None,
        *,
        unknown: UnknownMemberPolicy = "find",
        validation_reason: Optional[ValidationReason] = None,
        setup: Optional[bool] = None,
        retain_invalid: Optional[RetainInvalidPolicy] = None,
        report_invalid: Optional[ReportInvalidPolicy] = None,
        merge: bool = False,
        **kwargs: Any,
    ) -> Optional[List[ValidationResult]]:
        """Set repeated values and validate the complete proposal.

        With setup=True, return setup diagnostics without rejecting incomplete
        input. Ordinary setting errors retain their usual policy. Return None
        without setup or when joining an outer transaction.

        By default, replace the complete collection. With ``merge=True``,
        append values to a list-like collection or update a dictionary-like
        collection by key.

        Invalid-value retention and reporting are controlled independently by
        ``retain_invalid`` (``"none"``, ``"typed"`` or ``"all"``) and
        ``report_invalid`` (``"raise"``, ``"warn"`` or ``"ignore"``).
        ``values`` supplies the children, or one child name paired with
        ``value``. ``unknown`` controls child assignment lookup and
        ``validation_reason`` selects ``"set"`` or ``"parse"`` validation.
        """
        with ConfigurationTransaction.use(
            self, why=validation_reason, setup=setup, retain_invalid=retain_invalid,
            report_invalid=report_invalid,
        ) as transaction:
            self.stage(
                transaction,
                values,
                value,
                unknown=unknown,
                merge=merge,
                **kwargs,
            )
        return transaction.diagnostics

    def stage(
        self,
        transaction: ConfigurationTransaction,
        values: Optional[Union[Mapping[Any, Any], Iterable[Any], str]] = None,
        value: Any = None,
        *,
        unknown: UnknownMemberPolicy = "find",
        merge: bool = False,
        **kwargs: Any,
    ) -> bool:
        """Stage repeated ``values`` in ``transaction``.

        ``unknown`` controls descendant assignment. ``merge``
        updates the current collection instead of replacing it; ``kwargs`` are
        forwarded to descendant staging.
        """
        proposed = self._definition.create_object(self._parent)
        if merge:
            proposed._values = self._values.copy()
        if isinstance(values, str):
            if self._definition.is_repeated == BaseDefinition.Repeated.LIST_SECTION:
                values = [value]
            else:
                values = {values: value}
        elif value is not None:
            raise ValueError(
                "If value argument of Container.set method is given, the values have to be string name of the value"
            )
        elif values is None:
            values = ()

        items = values.items() if isinstance(values, Mapping) else enumerate(values)

        for key, child_values in items:
            if (
                merge
                and proposed._definition.is_repeated
                == BaseDefinition.Repeated.DICT_SECTION
                and key in proposed._values
            ):
                child = proposed._values[key]
            else:
                child = proposed._add(
                    None
                    if proposed._definition.is_repeated == BaseDefinition.Repeated.LIST_SECTION
                    else key
                )
            child.stage(
                transaction,
                child_values,
                unknown=unknown,
                **kwargs,
            )

        change = self.ContentsChange(self, proposed)
        self._values = proposed._values
        for child in self._raw_values():
            child._parent = self
        transaction.push(change)
        return True

    def __iter__(self):
        """Iterate over all members of the container"""
        if self._definition.is_repeated == BaseDefinition.Repeated.LIST_SECTION:
            yield from range(len(self))
        else:
            yield from self._values.keys()

    def items(self):
        return self._raw_items()

    def values(self):
        return self._raw_values()

    def is_allowed(self):
        # The collection is not a native occurrence; its rows evaluate conditions.
        return self.is_structurally_allowed()

    def _as_dict(self, get, *, explicit=False):
        """
        Return the content of the container as a dictionary.
        Nested containers will be transformed to dictionaries as well.
        """
        if not explicit and not self.is_allowed():
            return None
        if self._definition.is_repeated == BaseDefinition.Repeated.LIST_SECTION:
            # An empty occurrence still carries its position and defaults.
            out = [v._as_dict(get, explicit=explicit) or {} for v in self._raw_values()]
        else:
            out = {}
            for k, v in self._raw_items():
                out[k] = v._as_dict(get, explicit=explicit) or {}
        return out or None

    def __repr__(self):
        return super().__repr__() + "[]"

    def _save_to_file(self, file, name_in_grammar=None, delimiter="") -> bool:
        """Save the content of the container to the file (according to the definition)."""
        out = False
        for item in self._raw_values():
            if item._save_to_file(file, name_in_grammar, delimiter=delimiter):
                name_in_grammar = False
                delimiter = self._definition.repeated_delimiter
                out = True
        return out

    def _validate_value(self, why: str):
        """Validate the configuration data."""
        definition = self._definition
        values = self._raw_values()
        stored_count = len(self)
        count = (sum(definition._will_write(item) for item in values)
                 if why in ("setup", "save") else stored_count)
        optional = definition.is_optional_for(self)
        if not optional and not count and why in ("setup", "save"):
            ValidationResult.emit(DataValidityError(
                f"Non-optional section {definition.name} has no value to save",
                path=self._get_path(), complete_only=True,
            ))
        issue = definition.repeated_count.validate(self, count, why) if count or not optional else None
        if why == "setup" and count != stored_count:
            if issue is not None:
                issue.complete_only = True
            # Only block counts can reject an assignment.
            if definition.repetition_is_block:
                transaction = ConfigurationTransaction.current(self)
                if transaction is not None and transaction.setup:
                    issue = definition.repeated_count.validate(self, stored_count, "set") or issue
        ValidationResult.emit(issue)
        for item in values:
            item._validate(why)

    def values_of(self, name):
        values = self._raw_values()
        if not values:
            return np.empty((0,))
        type = next(iter(values))[name]._definition.type
        return type.array_from_values(item[name]() for item in values)
