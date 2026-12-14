"""In this file the common containers of configuration values are,
either for task or potential.

Configuration containers are classes, that holds configuration values
and other containers, and are able to write them to a configuration file,
and that are results of parsing of a configuration file.
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from contextlib import contextmanager
from .configuration import Configuration as BaseConfiguration, UnknownMemberPolicy
from .native_preset_io import reading_preset
from .file_utils import filename_from_file
import itertools
import re
from typing import Callable, Iterator, List, Mapping, Optional, Union, Any
from .configuration_transaction import ConfigurationTransaction
from .parsing_results import Values
from .warnings import (
    DataValidityError,
    ReportInvalidPolicy,
    RetainInvalidPolicy,
    ValidationReason,
    ValidationResult,
    catch_warnings_of,
)


class DisabledAttributeError(AttributeError):
    """This exception is raised, if the attribute of a container exists,
    but it is disabled. E.g. because it has no sense for the current data.
    """


class BaseConfigurationContainer(BaseConfiguration, ABC):
    """Configuration container, that holds members, either in classical way
    (see :class:ConfigurationContainer) or treat them in a special way
    """

    def copy(self, copy_values: bool = False):
        """Create a copy of the container

        Parameters
        ----------
        copy_values
          If true, the copy of values is done, so their modifications do not affects the container.
          (e.g. for numpy arrays)
        """
        d = self._definition
        out = d.result_class(definition=d)
        self._copy_values_to(out, copy_values)
        return out

    def _copy_values_to(self, target, copy_values):
        with ConfigurationTransaction.use(target, retain_invalid="all", report_invalid="ignore",
                                          transfer_equivalences=False) as transaction:
            target.stage(transaction, self.as_dict(copy=copy_values, only_changed="stored"),
                         unknown="add", _source="stored")

    @abstractmethod
    def values(self):
        """Return the configuration objects contained by this container."""

    def _inactive_items(self):
        if not self.is_allowed():
            yield from super()._inactive_items()
        else:
            for member in self.values():
                yield from member._inactive_items()

    def _has_any_value(self, include_inactive):
        return any(item.has_any_value(include_inactive=include_inactive) for item in self.values())

    def _is_changed(self, include_inactive):
        return any(item.is_changed(include_inactive=include_inactive) for item in self.values())

    def get_members(
        self,
        name: Any = None,
        unknown: UnknownMemberPolicy = "find",
        is_option: Optional[bool] = None,
        lower_case: bool = True,
        *,
        accept: Optional[Callable[[BaseConfiguration], bool]] = None,
    ) -> Iterator[BaseConfiguration]:
        """Return members selected by a path.

        ``None`` and leading parent operators are common to all containers;
        each concrete container implements lookup of its own members in
        :meth:`_get_members`.
        """
        if name is None:
            yield self
            return
        if isinstance(name, str) and not name:
            return
        if isinstance(name, str) and name.startswith(".."):
            parent = self._logical_parent
            if parent is not None:
                yield from parent.get_members(
                    name[2:],
                    unknown,
                    is_option,
                    lower_case,
                    accept=accept,
                )
            return
        yield from self._get_members(
            name,
            unknown,
            is_option,
            lower_case,
            accept=accept,
        )

    @abstractmethod
    def _get_members(
        self,
        name: Any,
        unknown: UnknownMemberPolicy,
        is_option: Optional[bool],
        lower_case: bool,
        *,
        accept: Optional[Callable[[BaseConfiguration], bool]],
    ) -> Iterator[BaseConfiguration]:
        """Return members owned directly or indirectly by this container."""
        raise NotImplementedError

    def get_member(
        self,
        name: Any,
        *,
        unknown: UnknownMemberPolicy = "find",
        is_option: Optional[bool] = None,
        lower_case: bool = True,
        accept: Optional[Callable[[BaseConfiguration], bool]] = None,
    ) -> BaseConfiguration:
        """Return the first matching member, raising ``KeyError`` if absent.

        ``unknown``, ``is_option``, ``lower_case`` and ``accept`` have the same
        meaning as in :meth:`get_members`.
        """
        members = self.get_members(
            name,
            unknown,
            is_option,
            lower_case,
            accept=accept,
        )
        try:
            return next(members)
        except StopIteration:
            raise KeyError(f"No member with name {name} in {self}") from None

    @property
    def definition(self):
        """The definition of the section.

        Returns
        -------
        ase2sprkkr.common.configuration_definitions.ContainerDefinition
        The definition of the section. I.e. the object that defines, which configuration values
        are in the section, their default values etc.
        """
        return self._definition


class ConfigurationContainer(BaseConfigurationContainer):
    """A container for configuration (problem-definition) options and/or sections.

    Options in the configuration (problem-definition) files are grouped to
    sections, sections are then grouped in a configuration file object.
    This is a base class for these containers.

    """

    class MemberChange:
        """Attachment of a custom member staged on a container."""

        def __init__(
            self, container: "ConfigurationContainer", member: BaseConfiguration
        ) -> None:
            """Record the custom ``member`` attached to ``container``."""
            self.container = container
            self.member = member

        def commit(self) -> None:
            pass

        def rollback(self) -> None:
            self.container.remove_member(self.member.structural_name)

    def __init__(self, definition, container=None):
        """Create the container and its members, according to the definition"""
        super().__init__(definition, container)
        """
      The members of the container, in a form of ``{obj.structural_name : obj}``
      """
        self._init_members_from_the_definition()

    def _init_members_from_the_definition(self):
        self._members = {}
        self._lowercase_members = {}
        """
      Non-hidden members of the containers, accesible via sanitized names.
      I.e. via names with whitespaces and other special characters replaced by underscore.
      These sanitized names are then used as names for "attributes" of this container, to
      make the members accesible via ``<container>.<member>`` notation.
      """
        self._interactive_members = {}
        for v in self._definition.members():
            if v.create_object:
                self._add(v.create_object(self))

    def items(self):
        """Members of the container. I.e. the options of the section, or sections
        of the configuration file e.t.c.

        Returns
        -------
        members: dict
        A dictionary of the shape ``{ name : member }``

        """
        return self._members

    def _resolve_alias(self, name, member):
        """Resolve a shared alias using the selected branch of its owner."""
        if name.lower() != member.structural_name.lower() and (owner := member.excluding_control()) is not None:
            return owner.resolve_alias(self, name)
        return member

    def _resolve_attribute_member(self, name: str) -> tuple[BaseConfiguration, int | None]:
        """
        Return an accessible member and optional numbered occurrence index.

        Search both the original and sanitized interactive names, and reject
        members which are hidden or disabled by their condition.
        """
        if "_members" not in self.__dict__:
            raise AttributeError(name)
        index = None
        out = self._get(name)
        if out is None:
            if match := re.fullmatch(r"(.+?)([0-9]+)", name):
                out = self._get(match[1])
            if out is None or not out._definition.is_repeated.is_numbered:
                raise AttributeError(f"No {name} member of {self._definition}")
            index = int(match[2])
        d = out._definition
        if d.is_hidden:
            raise DisabledAttributeError(
                f"member {name} of {self} is not directly accessible. "
                "Probably it"
                "s a hidden attribute used for some kind of logic, "
                "for which a direct access has no sense. If you really need "
                'an access to the attribute, you can use the "container['
                "name"
                ']" notation.'
            )
        allowed = out.is_allowed()
        if not allowed:
            if allowed is False:
                raise DisabledAttributeError(
                    f"member {name} of {self} is not accessible for "
                    "the current data. It is probably not available or has no sense "
                    "in this particular case (e.g. data file does not contain needed "
                    "data for it). If you eally need an access to the attribute, you can use the "
                    '"container['
                    "name"
                    ']" notation.'
                )
            else:
                raise DisabledAttributeError(str(allowed))
        return out, index

    def __getattr__(self, name):
        """
        The members of the container are accesible as attributes of the container, too.
        Either using their normal, or ``sanitized`` names.
        """
        if name.startswith("_"):
            raise AttributeError(name)
        try:
            out, index = self._resolve_attribute_member(name)
        except AttributeError as e:
            if isinstance(e, DisabledAttributeError):
                msg = str(e)
                cls = DisabledAttributeError
            else:
                msg = f"There is no value with name {name} in {self}.\nMaybe, you want to add a custom value using the add method?"
                cls = AttributeError
            raise cls(msg) from e
        return out if index is None else out[index]

    def __getitem__(self, name):
        """
        The members of the container are accesible using ``container["member name"]`` notation.
        """
        if isinstance(name, tuple):
            if not name:
                raise KeyError("An empty tuple not allowed as a key.")
            member = self[name[0]]
            return member if len(name) == 1 else member[name[1] if len(name) == 2 else name[1:]]

        if (member := self._get(name)) is None:
            raise KeyError(name)
        return member

    def _get(self, name, default=None, *, lower_case=False):
        if (member := self._members.get(name)) is not None:
            return member
        member = (self._lowercase_members.get(name.lower()) if lower_case
                  else self._interactive_members.get(name))
        return default if member is None else self._resolve_alias(name, member)

    def __dir__(self):
        """
        Expose the interactive_members in the container attribute listing.
        Interactive_members are the non-hidden members identified by their sanitized names.
        """
        members = (i for i in self._interactive_members.keys())
        if self._definition.dir_common_attributes:
            members = itertools.chain(members, super().__dir__())
        return members

    def __contains__(self, name):
        """The check for existence of a member with the given name."""
        if isinstance(name, tuple):
            if not name or (member := self._get(name[0])) is None:
                return False
            return len(name) == 1 or (name[1] if len(name) == 2 else name[1:]) in member
        return self._get(name) is not None

    def stage_clear(
        self,
        transaction: ConfigurationTransaction,
    ) -> bool:
        """Stage descendant clearing in ``transaction`` without validation."""
        transaction.record_parsed_values(self, None)
        changed = False
        for member in self._members.values():
            if member._definition.is_generated:
                continue
            changed = member.stage_clear(transaction) or changed
        return changed

    def _get_members(
        self,
        name: str,
        unknown: UnknownMemberPolicy,
        is_option: Optional[bool],
        lower_case: bool,
        *,
        accept: Optional[Callable[[BaseConfiguration], bool]],
    ) -> Iterator[BaseConfiguration]:
        """
        Get all the members of given name. According to ``unknown`` parameter,
        either only from self, or from any child containers, too.

        Parameters
        ----------
        name: str
          Name or dotted path of the requested member. Repeated sections can
          be selected with a bracketed index or key.

        unknown: str or None
          If unknown == 'find' and there is no member with a given name,
          try to find the first such-named item (case insensitive)
          in the descendant conainers.

        is_option: bool
          If set, limit to either Option or non-option items

        lower_case: bool
          If true, try to search for the lower-cased name

        accept: callable
          If given, return only members for which this predicate is true.
          A rejected direct member does not prevent searching descendants.

        Return
        ------
        value: mixed
        """
        if "." in name or "[" in name:
            section_name, child_name = (re.split(r"\.|(?=\[)", name, maxsplit=1)
                                        if "[" in name else name.split(".", 1))
            if not section_name:
                return
            members = self.get_members(
                section_name,
                unknown,
                lower_case=lower_case,
            )
            for member in members:
                if member._definition.is_option:
                    continue
                yield from member.get_members(
                    child_name,
                    unknown,
                    is_option,
                    lower_case,
                    accept=accept,
                )
            return

        member = self._get(name, lower_case=lower_case)

        if (
            member is not None
            and (is_option is None or member._definition.is_option is is_option)
            and (accept is None or accept(member))
        ):
            yield member
            return
        elif unknown == "find":
            search_name = name.lower() if lower_case else name
            for child in self:
                for found_member in child._find_members(
                    search_name, is_option, lower_case
                ):
                    if accept is None or accept(found_member):
                        yield found_member

    def get(self, name=None, unknown="find", is_option=True, *, default=...):
        """
        Get the value, either of self or of a child of a given name.

        Parameters
        ----------
        name: None or str
          If None, return contained values as a dictionary.
          Otherwise, return the value of the member with the given name.

        unknown: str or None
          If unknown == 'find' and there is no member with a given name,
          try to find the first such-named item (case insensitive)
          in the descendant conainers.
          unknown == 'find_exact' do the same, case sensitive.

        default : object, optional
          Value returned if the requested member does not exist. Otherwise
          raise KeyError. Existing members with no value still return None.

        Return
        ------
        value: mixed
        """
        if name is None:
            return self.as_dict(only_changed=False, generated=True)
        try:
            item = self.get_member(name, unknown=unknown, is_option=is_option)
        except KeyError:
            if default is ...:
                raise
            return default
        return item.as_dict(only_changed=False, generated=True)

    def set(
        self,
        values: Optional[Union[Mapping[str, Any], str]] = None,
        value: Any = None,
        *,
        unknown: UnknownMemberPolicy = "find",
        validation_reason: Optional[ValidationReason] = None,
        setup: Optional[bool] = None,
        retain_invalid: Optional[RetainInvalidPolicy] = None,
        report_invalid: Optional[ReportInvalidPolicy] = None,
        **kwargs: Any,
    ) -> Optional[List[ValidationResult]]:
        """Set values using independent retention and reporting policies.

        With setup=True, return complete setup diagnostics without rejecting
        incomplete input. Ordinary setting errors retain their usual policy.
        Return None without setup or when joining an outer transaction;
        its diagnostics are available after it exits.

        ``retain_invalid`` accepts ``"none"``, ``"typed"``, ``"all"`` or ``"adapt"``.
        ``"adapt"`` asks types to adjust transferred values before strict validation.
        ``report_invalid`` accepts ``"raise"``, ``"warn"`` or ``"ignore"``.
        Parsing defaults to retaining typed invalid values and warning. Other
        assignments default to discarding invalid values and raising.

        ``values`` is a mapping or one member name paired with ``value``;
        ``unknown`` selects lookup, addition, ignoring or failure behavior.
        ``validation_reason`` is ``"set"`` or ``"parse"``. Additional keyword
        arguments are treated as member assignments.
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
                **kwargs,
            )
        return transaction.diagnostics

    def stage(
        self,
        transaction: ConfigurationTransaction,
        values: Optional[Union[Mapping[str, Any], str]] = None,
        value: Any = None,
        *,
        unknown: UnknownMemberPolicy = "find",
        _source: str = "user",
        **kwargs: Any,
    ) -> bool:
        """
        Stage values in a transaction. This is the sole assignment-routing
        implementation for configuration containers.

        Usage:

        > input_parameters.set({'NITER': 5, 'NE': [10]})
        or
        > input_parameters.set(NITER=5, NE=[10])

        Parameters
        ----------

        values:
          Dictionary of values to be set, or the name of the value, if the value is given.

        value:
          Value to be set. Setting this argument require to pass string name to the values argument.

        unknown: 'add', 'find' or None
          How to handle unknown (not known by the definition) parameters.
          If 'find', try to find the values in descendant containers.
          If 'add', add unknown values as custom values.
          If None, throw an exception.
          Keyword only argument.

        transaction: ConfigurationTransaction
          Transaction receiving the staged changes.

        **kwargs: dict
          The values to be set (an alternative syntax as syntactical sugar)
        """
        if isinstance(values, str):
            assignments = {values: value}
        elif value is not None:
            raise ValueError(
                "If value argument of Container.set method is given, the values have to be string name of the value"
            )
        elif values is None:
            assignments = {}
        elif isinstance(values, Mapping):
            assignments = values
        else:
            raise ValueError("Only a mapping can be assigned to a section.")

        if isinstance(assignments, Values):
            _source = "parsed"
            transaction.record_parsed_values(self, assignments)
        if kwargs:
            assignments = dict(assignments)
            assignments.update(kwargs)

        changed = False
        items = assignments.items()
        if priority := self._definition.assignment_priority:
            items = sorted(items, key=lambda item: item[0].split(".", 1)[0].upper() not in priority)
        for name, assignment in items:
            changed = self.stage_value(
                transaction,
                name,
                assignment,
                unknown=unknown, _source="user" if name in kwargs else _source,
            ) or changed
        return changed

    def stage_value(
        self,
        transaction: ConfigurationTransaction,
        name: str,
        value: Any,
        *,
        unknown: UnknownMemberPolicy = "find",
        _source: str = "user",
    ) -> bool:
        """Resolve ``name`` and stage ``value`` using the supplied policies."""

        def accepts_value(member: BaseConfiguration) -> bool:
            """Return whether ``member`` accepts the proposed value."""
            return member._definition.accept_value(value)

        try:
            member = self.get_member(
                name,
                unknown=unknown,
                accept=accepts_value,
            )
        except KeyError:
            if unknown == "ignore":
                return False
            if unknown != "add":
                raise
            if "." in name:
                raise KeyError(
                    f"Cannot add dotted path {name} to {self}; "
                    "set the value through its containing section"
                ) from None
        else:
            return member.stage(
                transaction, value, unknown=unknown, _source=_source
            )

        with transaction.savepoint() as savepoint:
            change = transaction.push(self.stage_member(name))
            changed = change.member.stage(
                transaction, value, unknown="add", _source=_source
            )
            if not changed:
                savepoint.rollback()
        return changed

    def add(self, name: str, value=None):
        """
        Add custom value to the container

        Parameters
        ----------
        name: str
          Name of the added value

        value: value
          Value of the added value
        """
        with ConfigurationTransaction.use(self) as transaction:
            change = transaction.push(self.stage_member(name))
            if value is not None:
                change.member.stage(
                    transaction, value, unknown="add"
                )

    def stage_member(self, name: str) -> "ConfigurationContainer.MemberChange":
        """Attach custom member ``name`` and return its rollback change."""
        custom_class = self._definition.custom_class
        if custom_class is None:
            raise TypeError(
                f"Can not add custom members to a configuration class "
                f"{self._definition}"
            )
        if (name in self._members or any(native.lower() == name.lower()
                for native in self._definition.all_member_names())):
            raise TypeError(
                f"Section member {name} is already in the section "
                f"{self._definition}"
            )
        member = custom_class(name, self)
        change = self.MemberChange(self, member)
        self._add(member)
        return change

    def remove_member(self, name: str):
        """
        Remove a (previously added) custom value from the container
        """
        member = self._members[name]
        if not member._definition.removable:
            raise KeyError(f"No custom member with name {name} to remove")
        del self._members[name]

        iname = name.lower()
        if self._lowercase_members.get(iname) is member:
            del self._lowercase_members[iname]

        df = member._definition
        if not df.is_hidden:
            for iname in df.interactive_names():
                if self._interactive_members.get(iname) is member:
                    del self._interactive_members[iname]
                    iname = iname.lower()
                    if self._lowercase_members.get(iname) is member:
                        del self._lowercase_members[iname]

    def __iter__(self):
        """Iterate over all members of the container"""
        yield from self._members.values()

    def values(self):
        """Return the contained configuration values."""
        return self._members.values()

    @contextmanager
    def _resize_related(self, source, transaction, size):
        """Check shared length bounds before growing the source, then resize its peers."""
        lengths = getattr(self._definition, "_lengths_by_source", {})
        related = []
        for definition in lengths.get(source.structural_name, ()):
            option = self[definition.structural_name]
            if definition._length.resizable and bool(option.is_allowed()) == bool(source.is_allowed()):
                definition._check_resize_size(option, size)
                related.append((definition, option))
        yield
        for definition, option in related:
            definition._resize_sources(option, transaction, size, exclude=source)

    def _as_dict(self, get, *, explicit=False):
        """
        Return the content of the container as a dictionary.
        Nested containers will be transformed to dictionaries as well.

        Parameters
        ----------
        get
          This function will be applied to the options to (possible) obtain
          the values
        """
        if not explicit and not self.is_allowed():
            return None
        out = {}
        for i in self.values():
            value = i._as_dict(get, explicit=explicit)
            if value is not None:
                out[i.structural_name] = value
        if explicit and self._is_repeated_occurrence:
            return out
        return out or None

    def _find_members(self, name: str, is_option=None, lower: bool = False):
        """
        Iterates over a value of a given name in self or in any
        of owned subcontainers.

        Parameters
        ----------
        name: str
        A name of the sought options

        is_option:bool
        If True, find only options, if False, find only the others.

        lower:bool
        If True, find an option with given lowercased name (case insensitive)

        Returns
        -------
        value:typing.Optional[ase2sprkkr.common.options.Option]
        The first option of the given name, if such exists. ``None`` otherwise.
        """
        if is_option is not True and self._matches_name(name, lower):
            yield self
        for i in self.values():
            if i._definition.is_hidden:
                continue
            yield from i._find_members(name, is_option, lower)

    def _add(self, member):
        name = member.structural_name
        self._members[name] = member

        lname = name.lower()
        if lname not in self._lowercase_members:
            self._lowercase_members[lname] = member

        df = member._definition

        if not df.is_hidden:
            for iname in df.interactive_names():
                if iname not in self._interactive_members:
                    self._interactive_members[iname] = member
                    iname = iname.lower()
                    if iname not in self._lowercase_members:
                        self._lowercase_members[iname] = member

    def __setattr__(self, name, value):
        """Setting the (unknown) attribute of a section sets the value of the member
        with a given name"""
        if name[0] == "_" or name in self.__dict__ or hasattr(getattr(self.__class__, name, None), "__set__"):
            super().__setattr__(name, value)
        else:
            member, index = self._resolve_attribute_member(name)
            if index is None:
                member.set(value)
            else:
                member[index] = value

    def _validate_value(self, why: str):
        """Validate the configuration data. Raise an exception, if the validation fail.

        Parameters
        ----------
        why
          Type of the validation. Possible values
          ``save`` - Full validation, during save.
          ``set`` - Validation on user input. Allow required values not to be set.
          ``parse`` - Validation during parsing - some check, that are enforced by the parser, can be skipped.
        """
        if (why in ("setup", "save") and not self._definition.is_optional_for(self)
                and not self.has_any_value(include_inactive=False)):
            ValidationResult.emit(DataValidityError(
                f"Non-optional section {self._definition.name} has no value to save",
                path=self._get_path(), complete_only=True,
            ))
        parsed = ConfigurationTransaction.parsed_values(self)
        for item in self.values():
            item._validate(why, parsed)
        self._definition.run_validators(self, why)

class BaseSection(ConfigurationContainer):
    """A section of SPRKKR configuration - i.e. part of the configuration file."""


class Section(BaseSection):
    """A standard section of a task or potential (whose content is predefinded by SectionDefinition)"""

    @property
    def definition(self):
        """The definition of the section.

        Returns
        -------
        ase2sprkkr.common.configuration_definitions.ContainerDefinition
        The definition of the section. I.e. the object that defines, which configuration values
        are in the section, their default values etc.
        """
        return self._definition


class CustomSection(BaseSection):
    """Custom task section. Section created by user with no definition"""

    def remove(self):
        """Remove the custom section from the parent container"""
        self._parent.remove_member(self.structural_name)

    @classmethod
    def factory(cls, definition_type):
        """Create a factory for custom values.

        Parameters
        ----------
        definition_type: ase2sprkkr.common.configuration_definitions.BaseDefinition
          Type (definitions) of the custom values created by
          the resulting function

        Return
        ------
        factory: callable
          Factory function of the signature (name: str, container: ase2sprkkr.common.configuration_containers.ConfigurationContainer)
          that created a custom value or section of the given definition

        """

        def create(name, container):
            definition = definition_type(name)
            definition.removable = True
            return cls(definition, container)

        return create


class RootConfigurationContainer(ConfigurationContainer):
    """Base class for data of configuration/problem-definition files

    In addition to container capabilities, it can read its data from/to file.
    """

    name_in_grammar = False

    _filename = None

    def read_from_file(self, file, clear_first: bool = True,
                       allow_dangerous: bool = False, *, allow_incomplete=False,
                       report_invalid: Optional[ReportInvalidPolicy] = None):
        """Read data from a file

        Parameters
        ----------
        file: str or file
          File to read the data from

        clear_first
          Clear the container first.
          Otherwise, the data in the sections that are not present in the
          file are preserved.
        allow_dangerous
          Allow values violating type or other constraints.
        allow_incomplete
          Allow missing non-optional items and report their absence.
        report_invalid
          Validation reporting policy: "raise", "warn" (default for parsing),
          or "ignore".
        """
        # Feed grammar diagnostics through the same policy as semantic validation.
        # Failed parse attempts cannot emit partial diagnostics.
        with catch_warnings_of(ValidationResult) as parse_issues:
            values = self._definition.parse_file(
                file, allow_dangerous=allow_dangerous,
                allow_incomplete=allow_incomplete,
            )
        self._apply_parsed_values(values, parse_issues, clear_first=clear_first,
                                  report_invalid=report_invalid,
                                  filename=filename_from_file(file, None))

    def _apply_parsed_values(self, values, parse_issues, *, clear_first=True,
                             report_invalid=None, filename=None):
        # Preset fragments allow missing required fields, but not invalid supplied values.
        reason = "set" if reading_preset() else "parse"
        with ConfigurationTransaction.use(
            self, why=reason, report_invalid=report_invalid, transfer_equivalences=False
        ) as transaction:
            transaction.validation.add_semantic(parse_issues)
            if clear_first:
                self.stage_clear(transaction)
            self.stage(transaction, values, unknown="add")
            transaction.stage_attribute(self, "_filename", filename)

    @property
    def original_filename(self):
        return self._filename

    def find(self, name, unknown="find", is_option=True, lower_case=True, first=True):
        """Find a configuration value of a given name in the owned sections"""
        if first:
            return self.get_member(
                name,
                unknown=unknown,
                is_option=is_option,
                lower_case=lower_case,
            )
        return self.get_members(name, unknown, is_option, lower_case)
