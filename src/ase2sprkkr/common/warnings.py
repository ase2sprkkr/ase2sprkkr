"""
This module implement simple class that encapsulates the
warning about non-critical errors (or just suspicious data)
in configuration/data files.
"""

import warnings
from collections.abc import Iterable
from contextlib import contextmanager
from functools import partial, wraps
from typing import Any, Callable, Generator, List, Literal, Optional, Sequence, Type

from .backward_compatibility import ExceptionGroup


ValidationReason = Literal["set", "parse", "setup", "save"]
RetainInvalidPolicy = Literal["none", "typed", "all", "adapt"]
ReportInvalidPolicy = Literal["raise", "warn", "ignore"]


def only_complete(validator=None, *, with_reason=False):
    """Run a completeness check on parse, setup and save, never reject an edit.

    Use with_reason=True for checks that distinguish the complete phases.
    """
    if validator is None:
        return partial(only_complete, with_reason=with_reason)

    @wraps(validator)
    def validate(item, why, **kwargs):
        if why != "set":
            result = validator(item, why, **kwargs) if with_reason else validator(item, **kwargs)
            return ValidationResult.complete(result)
    return validate


@contextmanager
def catch_warnings_of(
    category: Type[Warning],
) -> Generator[List[Warning], None, None]:
    """Record warnings of ``category`` without swallowing other warnings.

    The standard :func:`warnings.catch_warnings` records every warning which
    passes the active filters; its ``category`` argument only installs another
    filter.  This wrapper separates the requested category and re-emits all
    other recorded warnings after restoring the surrounding warning context.

    The yielded list is populated when the context is left.

    Parameters
    ----------
    category
      Warning base class to collect; warnings outside this class are re-emitted.
    """
    recorded = ()
    selected = []
    try:
        with warnings.catch_warnings(record=True) as recorded:
            warnings.simplefilter("always", category)
            yield selected
    finally:
        for warning in recorded:
            if issubclass(warning.category, category):
                selected.append(warning.message)
            else:
                warnings.warn_explicit(
                    warning.message,
                    warning.category,
                    warning.filename,
                    warning.lineno,
                    source=warning.source,
                )


def _path_tuple(path):
    return tuple(path.split(".") if isinstance(path, str) else path)


class ValidationResult(UserWarning):
    """A diagnostic with zero or more affected configuration paths.

    Paths may be dotted strings or sequences of explicit components.
    An optional code identifies the diagnostic independently of its message.
    """

    paths = ()
    complete_only = False
    code = None

    def __init__(self, *args, path=None, paths=None, complete_only=False, code=None):
        super().__init__(*args)
        self.complete_only = complete_only
        self.code = code
        if path is not None and paths is not None:
            raise TypeError("Specify either path or paths.")
        self.paths = tuple(map(_path_tuple, paths)) if paths is not None else (
            (_path_tuple(path),) if path is not None else ()
        )

    @staticmethod
    def _normalize(result):
        if result is None:
            return ()

        invalid_result = TypeError(
            "A validator must return None, a ValidationResult, "
            "or an iterable of ValidationResult instances"
        )
        if isinstance(result, ValidationResult):
            results = (result,)
        elif isinstance(result, Iterable) and not isinstance(result, (str, bytes)):
            results = tuple(result)
        else:
            raise invalid_result

        if not all(isinstance(issue, ValidationResult) for issue in results):
            raise invalid_result
        return results

    @staticmethod
    def complete(result):
        """Mark completeness diagnostics that do not reject a setting transaction."""
        results = ValidationResult._normalize(result)
        for issue in results:
            issue.complete_only = True
        return results

    @staticmethod
    def emit(result: Any, *, path=None) -> None:
        """Emit fresh diagnostics, assigning the option path when absent."""
        for issue in ValidationResult._normalize(result):
            if path is not None and not issue.paths:
                issue.paths = (_path_tuple(path()),)
            warnings.warn(issue, stacklevel=3)

    @staticmethod
    def collect(
        callback: Callable[..., Any], *args: Any, **kwargs: Any
    ) -> List["ValidationResult"]:
        """Run ``callback(*args, **kwargs)`` and return its emitted results."""
        try:
            with catch_warnings_of(ValidationResult) as results:
                callback(*args, **kwargs)
        except ValidationResult as issue:
            results.append(issue)
        return results

    @staticmethod
    def report(
        results: Sequence["ValidationResult"],
        invalid: ReportInvalidPolicy = "raise",
    ) -> None:
        """Report every warning, then handle collected errors as requested.

        With ``invalid='raise'``, reporting is deliberately not interrupted by
        the first :class:`DataValidityError`: all ordinary validation warnings
        are emitted first and the collected errors are raised afterwards.
        For  ``'warn'`` respective ``'ignore'``, both the errors and warnings
        are emitted as warnings, or ignored, respectively.

        ``results`` is the collected validation output and ``invalid`` selects
        the ``"raise"``, ``"warn"`` or ``"ignore"`` reporting policy.
        """
        if invalid == 'ignore':
            return
        if invalid == 'warn':
            for result in results:
                warnings.warn(result, stacklevel=4)
        elif invalid == 'raise':
            errors = []
            for result in results:
                if isinstance(result, DataValidityError):
                    errors.append(result)
                else:
                    warnings.warn(result, stacklevel=4)
            if errors:
                if len(errors) == 1:
                    raise errors[0]
                message = "Validation failed: " + "; ".join(
                    str(error) for error in errors
                )
                raise DataValidityErrors(message, errors)
        else:
            raise ValueError(f"Unknown invalid-value reporting policy: {invalid!r}")

class DataValidityWarning(ValidationResult):
    """
    This Warning should be issued, if there are some invalid data
    or format problems, that should not yield a "hard error" which
    would prevent parsing the data.
    """

    @classmethod
    def warn(cls, out: Any) -> None:
        """Emit a warning whose message is built from ``out``."""
        warnings.warn(cls(out), stacklevel=2)


class DataValidityError(DataValidityWarning):
    """Validation error that prevents completing a configuration."""


class _RejectOptionValue(DataValidityError):
    """A semantic error that can be resolved by discarding an independent option edit."""

    def __init__(self, message, *, option):
        super().__init__(message)
        self.option = option


@contextmanager
def conversion_diagnostics(option):
    """Report conversion failures with the affected option's path."""
    with warnings.catch_warnings():
        warnings.simplefilter("error", DataValidityError)
        try:
            yield
        except DataValidityError as error:
            if not error.paths:
                error.paths = (_path_tuple(option._get_path()),)
            raise
        except (TypeError, ValueError, OverflowError) as error:
            raise DataValidityError(str(error), path=tuple(option._get_path().split("."))) from error


class DataValidityErrors(DataValidityError, ExceptionGroup):
    """An exception group containing at least one validity error."""

    def __init__(self, message: str, exceptions: Sequence[Exception]) -> None:
        """Initialize the exception-group base explicitly for Python 3.8."""
        ExceptionGroup.__init__(self, message, exceptions)

    def derive(self, exceptions: Sequence[Exception]) -> ExceptionGroup:
        """Preserve this type while the derived group has a validity error."""
        if any(isinstance(error, DataValidityError) for error in exceptions):
            return type(self)(self.message, exceptions)
        return ExceptionGroup(self.message, exceptions)


class _DiscardInvalidValue(Exception):
    """The proposed value was reported but must not be staged."""


class ValidationContext:
    """Validation rules and collected diagnostics of one transaction."""

    def __init__(
        self,
        why: ValidationReason,
        retain_invalid: Optional[RetainInvalidPolicy] = None,
        report_invalid: Optional[ReportInvalidPolicy] = None,
    ) -> None:
        """Create a context for validation phase ``why``.

        ``retain_invalid`` is ``"none"``, ``"typed"``, ``"all"`` or ``"adapt"``.
        Adaptation requests type-specific adjustments before strict retention;
        ``report_invalid`` is ``"raise"``, ``"warn"`` or ``"ignore"``.
        Phase-dependent defaults are used when either argument is ``None``.
        """
        if why not in ("set", "parse", "save"):
            raise ValueError(f"Unknown validation reason: {why!r}")
        if retain_invalid is None:
            retain_invalid = "typed" if why == "parse" else "none"
        if report_invalid is None:
            report_invalid = "warn" if why == "parse" else "raise"
        if retain_invalid not in ("none", "typed", "all", "adapt"):
            raise ValueError(
                f"Unknown invalid-value retention policy: {retain_invalid!r}"
            )
        if report_invalid not in ("raise", "warn", "ignore"):
            raise ValueError(
                f"Unknown invalid-value reporting policy: {report_invalid!r}"
            )
        self.why = why
        self.retain_invalid = retain_invalid
        self.report_invalid = report_invalid
        self.results = []
        self.parsed_values = {}
        self.rollback_required = False

    @property
    def retain_typed(self) -> bool:
        return self.retain_invalid in ("typed", "all")

    @property
    def retain_all(self) -> bool:
        return self.retain_invalid == "all"

    def add(self, result: ValidationResult) -> None:
        """Record a retained validation ``result``."""
        self.results.append(result)

    def discard(self, result: ValidationResult) -> None:
        """Record an unstaged invalid value and preserve raising atomicity."""
        self.results.append(result)
        if (
            isinstance(result, DataValidityError)
            and self.report_invalid == "raise"
        ):
            self.rollback_required = True

    def record_error(self, issue: DataValidityError, *, retain=False) -> None:
        """Record a retained error or reject the proposed value."""
        if not retain:
            self.discard(issue)
            raise _DiscardInvalidValue from issue
        self.add(issue)

    def retain_converted(self, results: Sequence[ValidationResult]) -> bool:
        """Record converted-value diagnostics; return whether the retained value is invalid."""
        invalid = any(isinstance(result, DataValidityError) for result in results)
        if invalid and not self.retain_typed:
            for result in results:
                self.discard(result)
            raise _DiscardInvalidValue
        self.results.extend(results)
        return invalid

    def add_semantic(self, results: Sequence[ValidationResult]) -> None:
        """Record semantic ``results`` and request rollback when required."""
        self.results.extend(results)
        if not self.retain_typed and any(
            isinstance(result, DataValidityError) for result in results
        ):
            self.rollback_required = True

    def report(self) -> None:
        """Apply the configured reporting policy to all recorded results."""
        ValidationResult.report(self.results, self.report_invalid)
