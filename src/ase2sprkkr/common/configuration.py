"""This module contains just a base class for both configuration values - :class:`Options<ase2sprkkr.common.options.Option>`
and configuration containers - :class:`Sections<ase2sprkkr.common.configuration_containers.Section>`.
"""

from typing import List, Literal, Optional, Union
from .configuration_transaction import ConfigurationTransaction
from .warnings import (
    DataValidityWarning,
    ReportInvalidPolicy,
    ValidationReason,
    ValidationResult,
)
import warnings


UnknownMemberPolicy = Optional[Literal["find", "add", "ignore", "fail"]]


class Configuration:
    """The common base class for all configurations values and containers. I.e.
    for :class:`Options<ase2sprkkr.common.options.Option>` and :class:`Sections<ase2sprkkr.common.configuration_containers.Section>`.
    """

    # A standalone option can also be the root of a transaction.
    _active_transaction: Optional[ConfigurationTransaction] = None
    _running_post_change_hooks: bool = False

    def __init__(self, definition, container=None):
        """
        Create the object. Just sets the two properties from the parameters.

        Parameters
        ----------
        definition: ase2sprkkr.common.configuration_definitions.BaseDefinition
          Definition of this configuration object.

        container: ase2sprkkr.common.configuration_containers.ConfigurationContainer
          The container, that owns this configuration object.
        """

        self._definition = definition
        """
      The "definition" of the option or section. The definition determines
      the name(s), value type(s) etc... contained in the configuration object.
      Instance of :class:`ase2sprkkr.common.configuration_definitions.BaseDefinition`
      """

        self._parent = container
        """
      The parent container. I.e. the container that holds this object (e.g.
      for a value it is the section that owns the value)
      Instance of :class:`ase2sprkkr.common.configuration_containers.ConfigurationContainer`
      """

    @property
    def _is_repeated_occurrence(self):
        return (self._parent is not None
                and self._parent._definition is self._definition)

    @property
    def _logical_parent(self):
        """Parent in the definition tree, skipping a repeated-section collection."""
        if self._is_repeated_occurrence:
            return self._parent._parent
        return self._parent

    def excluding_control(self):
        return self._definition.excluding_control(self._logical_parent)

    def is_structurally_allowed(self):
        return self.excluding_control() is None

    def _matches_name(self, name, lower_case):
        """Match a structural name directly, or an alias of an active branch."""
        return (self._definition.has_name(name, lower_case)
                and (name == (self.structural_name.lower() if lower_case else self.structural_name)
                     or self.is_structurally_allowed()))

    def has_any_value(self, *, include_inactive=True):
        """Whether the runtime item contains a value, including inactive state by default."""
        return (include_inactive or bool(self.is_allowed())) and self._has_any_value(include_inactive)

    def is_changed(self, *, include_inactive=True):
        """Whether the runtime item differs from its defaults."""
        return (include_inactive or bool(self.is_allowed())) and self._is_changed(include_inactive)

    def _has_any_value(self, include_inactive):
        return False

    def _is_changed(self, include_inactive):
        return False

    def is_allowed(self):
        """Return the local condition result for this runtime occurrence."""
        if not self.is_structurally_allowed():
            return False
        condition = self._definition.condition
        return True if condition is None else condition(self)

    def has_stored_value(self):
        """Whether the item carries explicit stored state, including inactive state."""
        return self.as_dict(only_changed="stored") is not None

    def _validate(self, why, parsed=None):
        """Validate activity and native presence before validating the active item."""
        definition = self._definition
        allowed = self.is_allowed()
        owner = None if allowed else self.excluding_control()
        if owner is not None:
            if owner.validate_inactive_member(self, parsed is not None and parsed.has_member(self.structural_name)):
                return
        elif parsed is not None:
            missing = (definition.is_stored and definition.deferred_presence
                       and not parsed.has_member(self.structural_name)
                       and not definition.is_optional_for(self))
            if missing:
                parsed.missing_required(self._get_path())
            if definition.validate_parsed is not None:
                definition.validate_parsed(self, parsed)
            if missing and not definition.is_option:
                return
        if allowed:
            self._validate_value(why)
        elif why in ("setup", "save") and self.has_stored_value():
            ValidationResult.emit(DataValidityWarning(
                f"Input item {self._get_path()} is inactive and will not be saved",
                path=self._get_path(),
            ))

    def _get_path(self, include_root=False):
        """Return the configuration path, including repeated-section indices."""
        name = self.structural_name
        parent = self._logical_parent
        if parent is not self._parent:
            name += f"[{self._parent._key_of(self)}]"
        if parent is not None and (include_root or parent._parent is not None):
            return f"{parent._get_path(include_root)}.{name}"
        return name

    @property
    def _root(self):
        """Root runtime configuration, or self for a standalone item."""
        return self._parent._root if self._parent is not None else self

    def clear(self) -> None:
        """Transactionally clear this item and validate the resulting tree."""
        with ConfigurationTransaction.use(self) as transaction:
            self.stage_clear(transaction)

    def clear_inactive(self) -> None:
        """Discard stored values of currently inactive items in one transaction.

        Active values and defaults are unchanged. Normal clearing rules apply
        to related inactive values. Repeated section occurrences retain their
        positions unless the entire collection is inactive.
        """
        with ConfigurationTransaction.use(self) as transaction:
            items = self._inactive_items()
            parent = self._parent
            while parent is not None:
                if not parent.is_allowed():
                    items = (self,) if self.has_stored_value() else ()
                    break
                parent = parent._parent
            # Snapshot activity before clearing any values used by conditions.
            for item in tuple(items):
                item.stage_clear(transaction)

    def _inactive_items(self):
        if not self.is_allowed() and self.has_stored_value():
            yield self

    @property
    def name(self):
        """Return the name of the option/section. The name is defined by the definition
        of the object.

        Returns
        -------
        name: str
        The name of the object.
        """
        return self._definition.name

    @property
    def structural_name(self):
        """Unique identity of the option or section within its parent."""
        return self._definition.structural_name

    def _as_dict(self, get, *, explicit=False):
        raise NotImplementedError()

    @staticmethod
    def as_dict_getter(only_changed: Union[bool, str] = "default", generated=False, copy=False):
        explicit = only_changed in ("explicit", "stored")
        if only_changed == "default":

            def pick_only_changed(d):
                return not d.is_always_added
        elif only_changed == "basic":

            def pick_only_changed(d):
                return d.is_expert
        elif explicit:

            def pick_only_changed(_d):
                return False
        else:
            only_changed = bool(only_changed)

            def pick_only_changed(d):
                return only_changed

        def get(self):
            d = self._definition
            if d.is_generated and not generated:
                return None
            if explicit:
                v = self._value
            elif pick_only_changed(d):
                v, changed = self.value_and_changed(unpack=False)
                if not changed:
                    return None
            else:
                v = self(all_values=True, unpack=False)
            if copy and v is not None:
                v = d.copy_value(v, all_values=True)
            return v if only_changed == "stored" else d.unpack_value(v)

        return get

    def as_dict(self, only_changed: Union[bool, str] = "basic", generated=False, copy=False, getter=None):
        """Return the value of self, in the case of container as a dictionary. To be redefined in the descendants.

        Parameters
        ----------
        only_changed
          Return only changed values, or all of them?
          If True, return only the values, that differ from the defaults.
          If False, return all the values.
          The default value ``basic`` means, return all non-expert values
          and all the changed expert values.
          ``explicit`` means all explicitly set values, including inactive
          options and values equal to their defaults; ``stored`` retains dangerous wrappers.
        """
        if not getter:
            getter = self.as_dict_getter(only_changed, generated, copy)
        return self._as_dict(getter, explicit=only_changed in ("explicit", "stored"))

    to_dict = as_dict

    def show(self):
        """Print the configuration, as it will be saved into the configuration/problem definition file."""
        print(self.to_string())

    @property
    def info(self):
        return self._definition.info()

    @property
    def doc(self):
        return self._definition.description()

    def help(self, verbose=False, show_hidden=False):
        if verbose is True:
            verbose = "all"
        elif verbose is False:
            verbose = True
        print(self._definition.description(verbose, show_hidden))

        global _help_warning_printed
        if not _help_warning_printed:
            import __main__ as main

            if verbose is True and not hasattr(main, "__file__"):  # I'm in repl
                print(
                    "\n You can use <Configuration>.help(True) for a more detailed description of the possible configuration options. Enjoy ASE2SPRKKR!\n"
                )
            _help_warning_printed = True

    def __repr__(self):
        d = self._definition
        out = d.configuration_type_name
        out = out + " " + d.name.upper()
        return out

    def check_for_errors(
        self, why: str = "save", print: bool = True
    ) -> List[warnings.WarningMessage]:
        """Return validation warnings for phase ``why`` and optionally print them."""
        with warnings.catch_warnings(record=True) as found:
            warnings.simplefilter("always", DataValidityWarning)
            self.validate(why, report_invalid="warn")
        if print:
            for warning in found:
                warnings.showwarning(
                    message=warning.message,
                    category=warning.category,
                    filename=warning.filename,
                    lineno=warning.lineno,
                )
        return found

    def validate(
        self,
        why: ValidationReason = "save",
        report_invalid: Optional[ReportInvalidPolicy] = None,
    ) -> List[ValidationResult]:
        """Validate this configuration.

        Parameters
        ----------
        why
          Validation phase: ``set``, ``parse``, ``setup`` (before save-only values) or ``save``.

        report_invalid
          ``"raise"``, ``"warn"`` or ``"ignore"``. By default, errors
          warn after parsing and raise while setting or saving.

        """
        if why not in ("set", "parse", "setup", "save"):
            raise ValueError(f"Unknown validation reason: {why!r}")
        if report_invalid is None:
            report_invalid = "warn" if why == "parse" else "raise"
        results = ValidationResult.collect(self._validate, why)
        ValidationResult.report(results, report_invalid)
        return results

    def _save_to_file(self, file, name_in_grammar=None, delimiter=""):
        """Delegate native serialization to the definition's output handler."""
        return self._definition._save_to_file(file, self, name_in_grammar, delimiter)

    def save_to_file(self, file, *, validate: Union[str, bool] = "save"):
        """Save the configuration to a file in a given format.

        This routine do some basic stuff and then call _save_to_file routine,
        that contains the implementation specific for the type of the
        configuration container/value.

        Parameters
        ----------
        file: str or file
          File to read the data from

        validate
          Validation mode. ``True`` and ``"save"`` perform strict save
          validation, ``False`` skips validation, and ``"warning"`` performs
          save validation without raising :class:`DataValidityError` results.
          ``"set"`` can be used to allow values that are only required when
          saving.
        """
        if validate is True:
            self.validate("save")
        elif validate is False:
            pass
        elif validate == "warning":
            self.validate("save", report_invalid="warn")
        else:
            self.validate(validate)

        if not hasattr(file, "write"):
            with open(file, "w") as file:
                out = self._save_to_file(file)
                file.flush()
        else:
            out = self._save_to_file(file)
            file.flush()
        return out

    def to_string(self, *, validate: Union[str, bool] = "warning"):
        """
        Return the configuration (problem definition) in a string.

        Parameters
        ----------
        Validate. How to validate before retrieving. See the method
        validate.
        Default 'warning' means the same as 'save', but only throw a warning.

        Returns
        -------
        configuration:str
        The configuration, as it should be saved in a configuration/problem definition file.
        """
        from io import StringIO

        s = StringIO()
        self.save_to_file(s, validate=validate)
        return s.getvalue()

_help_warning_printed = False
