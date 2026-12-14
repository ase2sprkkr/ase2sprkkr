"""Transactional staging and committing of configuration changes."""

from __future__ import annotations

from contextlib import contextmanager, suppress
from types import TracebackType
from typing import Any, Callable, Dict, Optional, Sequence, Type, TYPE_CHECKING

from .backward_compatibility import ExceptionGroup
from .warnings import (
    DataValidityError,
    DataValidityErrors,
    _DiscardInvalidValue,
    _RejectOptionValue,
    ReportInvalidPolicy,
    RetainInvalidPolicy,
    ValidationContext,
    ValidationReason,
    ValidationResult,
)

if TYPE_CHECKING:
    from .configuration import Configuration as BaseConfiguration


class PostChangeHookError(RuntimeError, ExceptionGroup):
    """One or more post-change hooks failed after a successful commit."""

    def __init__(self, message: str, exceptions: Sequence[Exception]) -> None:
        """Initialize the exception-group base explicitly for Python 3.8."""
        ExceptionGroup.__init__(self, message, exceptions)

    def derive(self, exceptions: Sequence[Exception]) -> ExceptionGroup:
        """Create the same group type for the selected ``exceptions``."""
        return type(self)(self.message, exceptions)


class ConfigurationTransaction:
    """Context manager for temporary configuration mutations.

    Staged objects hold their proposed state directly, so ordinary container
    traversal sees the complete proposal. A context exit commits the changes
    unless an exception or the validation policy requires rollback.

    With setup=True, diagnostics are collected for the validated proposal
    and become available after exiting the outer transaction. If a
    non-raising reporting policy permits a rollback, they may describe the
    rejected proposal rather than the restored configuration.

    Mutable values are the real objects. Their in-place mutations deliberately
    cannot be rolled back by this transaction.
    """

    class _Savepoint:
        """A position in the change log, independent of validation."""

        def __init__(self, transaction: "ConfigurationTransaction") -> None:
            self._transaction = transaction
            self._position = None

        def __enter__(self) -> "ConfigurationTransaction._Savepoint":
            if self._position is not None:
                raise RuntimeError("The savepoint is already active")
            self._transaction._require_active()
            self._position = len(self._transaction._changes)
            return self

        def __exit__(self, exception_type, exception, traceback) -> bool:
            try:
                if exception_type is not None:
                    self.rollback()
            finally:
                self._position = None
            return False

        def changed_options(self):
            """Return distinct options changed since entering this savepoint."""
            if self._position is None:
                raise RuntimeError("The savepoint is not active")
            return tuple(dict.fromkeys(
                change.option for change in self._transaction._changes[self._position:]
                if hasattr(change, "option")
            ))

        def rollback(self):
            """Undo changes since entry without discarding diagnostics."""
            if self._position is None:
                raise RuntimeError("The savepoint is not active")
            self._transaction._rollback_after(self._position)

    class _AssignmentChange:
        """A reversible assignment without a post-change hook."""

        def __init__(self, assign, previous, value):
            self.assign = assign
            self.previous = previous
            assign(value)

        def commit(self):
            pass

        def rollback(self):
            self.assign(self.previous)

    def __init__(
        self,
        configuration: "BaseConfiguration",
        *,
        why: ValidationReason = "set",
        setup: bool = False,
        retain_invalid: Optional[RetainInvalidPolicy] = None,
        report_invalid: Optional[ReportInvalidPolicy] = None,
        transfer_equivalences: Optional[bool] = None,
    ) -> None:
        """Create a root-scoped transaction; disable transfers for exact state restoration."""
        if setup and why != "set":
            raise ValueError("setup=True is only valid for setting transactions")
        self.setup = setup
        self.diagnostics = None
        self._root = configuration._root
        self._rules = (why, retain_invalid, report_invalid)
        self._validation = None
        self._changes = []
        self._transfer_equivalences = why == "set" and transfer_equivalences is not False

    @property
    def validation(self) -> ValidationContext:
        """Validation context of the active transaction."""
        self._require_active()
        return self._validation

    @classmethod
    def current(
        cls, configuration: "BaseConfiguration"
    ) -> Optional["ConfigurationTransaction"]:
        """Return the active transaction for ``configuration``, if any."""
        return configuration._root._active_transaction

    @classmethod
    def parsed_values(cls, section):
        """Return the input parsed for this section in the active transaction."""
        if section is not None:
            transaction = cls.current(section)
            if transaction is not None:
                return transaction.validation.parsed_values.get(section)
        return None

    def record_parsed_values(self, section, values):
        """Record a parsed section, or forget it when the section is cleared."""
        records = self.validation.parsed_values
        previous = records.get(section)
        if previous is not values:
            self._stage_assignment(lambda value: records.__setitem__(section, value),
                                   previous, values)

    def stage_attribute(self, obj, name, value):
        """Assign an attribute and capture its previous value for rollback."""
        self._stage_assignment(lambda value: setattr(obj, name, value),
                               getattr(obj, name), value)

    def _stage_assignment(self, assign, previous, value):
        self.push(self._AssignmentChange(assign, previous, value))

    @classmethod
    @contextmanager
    def use(
        cls,
        configuration: "BaseConfiguration",
        *,
        why: Optional[ValidationReason] = None,
        setup: Optional[bool] = None,
        retain_invalid: Optional[RetainInvalidPolicy] = None,
        report_invalid: Optional[ReportInvalidPolicy] = None,
        transfer_equivalences: Optional[bool] = None,
    ):
        """Join a transaction, inheriting any unspecified mutation rules."""
        transaction = cls.current(configuration)
        if transaction is None:
            with cls(
                configuration, why="set" if why is None else why,
                setup=bool(setup), retain_invalid=retain_invalid, report_invalid=report_invalid,
                transfer_equivalences=transfer_equivalences,
            ) as transaction:
                yield transaction
        else:
            validation = transaction.validation
            if (
                (why is not None and why != validation.why)
                or (setup is not None and setup != transaction.setup)
                or (retain_invalid is not None and retain_invalid != validation.retain_invalid)
                or (report_invalid is not None and report_invalid != validation.report_invalid)
                or (validation.why == "set" and transfer_equivalences is not None
                    and transfer_equivalences != transaction._transfer_equivalences)
            ):
                raise ValueError("Mutation rules must match the active transaction")
            with transaction.savepoint():
                yield transaction

    def __enter__(self) -> "ConfigurationTransaction":
        if self._root._active_transaction is not None:
            raise RuntimeError("Use ConfigurationTransaction.use() to join an active transaction")
        if self._root._running_post_change_hooks:
            raise RuntimeError("A configuration cannot be changed from its post-change hooks")
        root = self._root
        switches = getattr(root._definition, "equivalence_switches", ()) if self._transfer_equivalences else ()
        self._equivalence_states = [(switch, section, switch.active_equivalences(section))
                                    for path, switch in switches
                                    for section in (root[path] if path else root,)]
        self.diagnostics = None
        self._validation = ValidationContext(*self._rules)
        self._root._active_transaction = self
        return self

    def __exit__(
        self,
        exception_type: Optional[Type[BaseException]],
        exception: Optional[BaseException],
        traceback: Optional[TracebackType],
    ) -> bool:
        self._require_active()
        validation = self.validation
        hooks = {}
        try:
            if exception_type is None:
                self._validate_changes()
            if exception_type is not None or validation.rollback_required:
                self._rollback_after(0)
            else:
                hooks = self._commit()
        except BaseException:
            self._rollback_after(0)
            raise
        finally:
            self._changes.clear()
            self._equivalence_states.clear()
            self._validation = None
            self._root._active_transaction = None

        if exception_type is None:
            self._report(validation, hooks)
        return False

    def _report(self, validation, hooks):
        """Report diagnostics and post-commit hook failures once."""
        errors = []
        try:
            if hooks:
                self._run_hooks(hooks)
        except PostChangeHookError as error:
            errors.append(error)

        try:
            validation.report()
        except Exception as error:
            errors.insert(0, error)

        if len(errors) == 1:
            raise errors[0]
        if errors:
            group = (
                DataValidityErrors
                if any(isinstance(error, DataValidityError) for error in errors)
                else ExceptionGroup
            )
            raise group("Configuration validation and post-change hooks failed", errors)

    def _require_active(self) -> None:
        if self._root._active_transaction is not self:
            raise RuntimeError(
                "A configuration transaction can only be used inside its "
                "active context manager"
            )

    @contextmanager
    def try_stage(self):
        """Stage a speculative change, rolling back invalid proposals silently."""
        previous = self.validation
        self._validation = ValidationContext(previous.why)
        try:
            with suppress(DataValidityError, _DiscardInvalidValue), self.savepoint() as savepoint:
                yield savepoint
                previous.results.extend(self._validation.results)
        finally:
            self._validation = previous

    def push(self, change: Any, *, explicit=False) -> Any:
        """Record a reversible change, optionally marking an explicit edit."""
        try:
            self._require_active()
        except RuntimeError:
            change.rollback()
            raise
        if explicit:
            change.explicit = True
        self._changes.append(change)
        return change

    def has_changed(self, option: "BaseConfiguration") -> bool:
        """Whether the option has a staged change not undone by a savepoint."""
        self._require_active()
        return any(getattr(change, "option", None) is option for change in self._changes)

    def last_explicit_edit(self, *options):
        """Return the most recently explicitly edited option, if any."""
        self._require_active()
        return next((change.option for change in reversed(self._changes)
                     if getattr(change, "explicit", False) and change.option in options), None)

    def savepoint(self) -> "ConfigurationTransaction._Savepoint":
        """Return a structural savepoint in the current transaction."""
        self._require_active()
        return self._Savepoint(self)

    def _validate_changes(self):
        """Revalidate only after rejecting independent option edits."""
        validation = self.validation
        while True:
            before = len(self._changes)
            diagnostics = len(validation.results)
            if not validation.rollback_required:
                for switch, container, previous in self._equivalence_states:
                    switch.transfer_equivalences(container, previous, self)
            results = ValidationResult.collect(
                self._root._validate, "setup" if self.setup else validation.why
            )
            if validation.rollback_required or validation.retain_typed or validation.report_invalid == "raise":
                break
            rejected = {issue.option: issue for issue in results
                        if isinstance(issue, _RejectOptionValue) and self._independent_changes(issue.option)}
            if not rejected:
                break
            # Recompute equivalences from the surviving explicit edits.
            self._rollback_after(before)
            del validation.results[diagnostics:]
            for option, issue in rejected.items():
                for change in reversed(self._independent_changes(option)):
                    change.rollback()
                    self._changes.remove(change)
                validation.discard(issue)
        if self.setup:
            self.diagnostics = [*validation.results, *results]
            # Complete checks describe the candidate, not the validity of this
            # assignment. Return warnings rather than emitting them twice.
            validation.results[:] = [issue for issue in validation.results
                                     if isinstance(issue, DataValidityError)]
            results = [issue for issue in results
                       if isinstance(issue, DataValidityError) and not issue.complete_only]
        validation.add_semantic(results)

    def _independent_changes(self, option):
        """Return explicit edits that can be undone without coordinated resizing."""
        parent = option._parent
        if parent is not None and any(
            d._length.resizable for d in getattr(parent._definition, "_lengths_by_source", {}).get(option.structural_name, ())
        ):
            return ()
        changes = [c for c in self._changes if getattr(c, "option", None) is option]
        return changes if all(getattr(c, "explicit", False) for c in changes) else ()

    def _rollback_after(self, position: int) -> None:
        """Undo changes after a position in the change log."""
        while len(self._changes) > position:
            self._changes.pop().rollback()

    def _commit(self) -> Dict[Any, Callable[[Any], None]]:
        """Commit staged objects and collect their post-change hooks."""
        hooks = {}
        for change in self._changes:
            hook = change.commit()
            if hook:
                option, callback = hook
                hooks[option] = callback
        return hooks

    def _run_hooks(self, hooks: Dict[Any, Callable[[Any], None]]) -> None:
        """Run registered ``hooks`` after closing the transaction."""
        errors = []
        self._root._running_post_change_hooks = True
        try:
            for option, hook in hooks.items():
                try:
                    hook(option)
                except Exception as error:
                    errors.append(error)
        finally:
            self._root._running_post_change_hooks = False
        if errors:
            raise PostChangeHookError(
                "Configuration was already committed, but post-change hooks failed",
                errors,
            )

    def __repr__(self) -> str:
        return f"<Configuration transaction for {self._root}>"
