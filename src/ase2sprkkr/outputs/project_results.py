"""Rehydrate SPR-KKR results from project run records."""

from __future__ import annotations

import logging

import pyparsing as pp

from ..common.process_output_reader import ProcessExitError
from ..common.warnings import DataValidityError
from ..common.module_registry import RegistryEntryNotFound
from kkrunner.runs.processing import CapturedResultUnavailable, read_captured_result
from kkrunner.runs import FailurePhase
from kkrunner.runs.stores import resolve_record
from kkrunner import RunFileState, RunState
from ..input_parameters.input_parameters import InputParameters
from ..input_parameters.task_definition import TaskMismatchError
from .reader_registry import reader_registry
from .output_only_result import OutputOnlyResult


logger = logging.getLogger(__name__)
# Only recognized native output errors are recoverable; arbitrary ValueError,
# TypeError, KeyError and AttributeError still indicate a possible defect.
_UNPARSABLE_OUTPUT_ERRORS = (
    EOFError, UnicodeError, pp.ParseBaseException, DataValidityError,
    ProcessExitError,
)


class ProjectResultUnavailableError(RuntimeError):
    """A stored run cannot be reconstructed as its historical TaskResult."""

    def __init__(self, record, message):
        self.record = record
        super().__init__(f"Run {record.id}: {message}")


class UnrecoverableProjectResultError(ProjectResultUnavailableError):
    """The persisted metadata is insufficient to reconstruct this result."""


def application_metadata(record):
    """Validate and read the immutable SPR-KKR namespace of a generic record."""
    metadata = record.metadata.get("ase2sprkkr")
    if not isinstance(metadata, dict) or not isinstance(metadata.get("task"), str):
        raise UnrecoverableProjectResultError(record, "missing SPR-KKR task metadata")
    return metadata


def _task_definition_for_record(record):
    task = application_metadata(record)["task"]
    try:
        return InputParameters.task_registry[task]
    except RegistryEntryNotFound:
        raise UnrecoverableProjectResultError(record, f"unknown persisted task {task!r}") from None


def _reader_for_record(record, input_file, *, task_definition=None):
    """Create a reader using only the already verified original input."""
    if task_definition is None:
        task_definition = _task_definition_for_record(record)
    metadata = application_metadata(record)
    task, schema = metadata["task"], metadata.get("input_definition")
    parameters = None
    if input_file is not None and schema is not None:
        registry = InputParameters.input_parameters_registry
        try:
            definition = registry[schema]
        except RegistryEntryNotFound:
            raise UnrecoverableProjectResultError(
                record, f"unknown persisted input definition {schema!r}"
            ) from None
        try:
            parameters = registry.read_for_task(task_definition, input_file, input_definition=definition)
        except TaskMismatchError as exc:
            raise UnrecoverableProjectResultError(
                record, f"persisted task does not match historical input ({task!r} != {exc.task_name!r})"
            ) from exc
    return reader_registry.class_for_task(task_definition)(
        parameters, None, record.execution.directory.local, task_name=task,
    )


def read_outcome(reader, outcome, *, unparsed_record=None):
    """Interpret one captured outcome using a prepared or reconstructed reader."""
    try:
        result = reader.read_from_file(
            outcome.output_file,
            error=outcome.error_file,
            return_code=outcome.return_code,
            input_file=outcome.input_file,
            file_manifest=outcome.files,
        )
    except _UNPARSABLE_OUTPUT_ERRORS as exc:
        if unparsed_record is None:
            raise
        logger.warning(
            "Cannot parse run %s; attempting OUT-only result",
            unparsed_record.id, exc_info=True,
        )
        result = OutputOnlyResult(unparsed_record, exc)
    return result


def _result_processor_for_record(record, *, allow_unparsed=False):
    """Reconstruct only the application reader; use the same outcome parser."""
    task_definition = _task_definition_for_record(record)

    def process_result(outcome):
        reader = _reader_for_record(record, outcome.input_file, task_definition=task_definition)
        return read_outcome(
            reader, outcome,
            unparsed_record=record if allow_unparsed else None,
        )

    return process_result


def attach_project_run(
    manager,
    run,
    *,
    callback=None,
    output_listener=None,
):
    """Reconnect an active execution whose output is not yet confirmed published."""
    record = resolve_record(run, manager.store)
    if record.file_state.is_finalizing or (
        record.file_state == RunFileState.FAILED
        and record.file_failure_phase == FailurePhase.DOWNLOAD
    ):
        raise ProjectResultUnavailableError(
            record, "use finish_project_files() to complete file collection"
        )
    if not record.is_active:
        raise ProjectResultUnavailableError(
            record, f"run files are already finalized ({record.file_state.value})"
        )

    if record.file_state in (RunFileState.READY, RunFileState.POSTPROCESSING):
        raise ProjectResultUnavailableError(
            record, "files are ready for local processing; use retry_project_postprocessing()"
        )

    # Only immutable task metadata is resolved before acquiring ownership.
    process_result = _result_processor_for_record(record)

    def completed(record, result):
        from .task_result import TaskResult
        if isinstance(result, TaskResult):
            result._bind_run_record(record)
        if callback is not None:
            callback(result)

    return manager.attach(
        record,
        process_result=process_result,
        callback=completed,
        output_listener=output_listener,
    )


def finish_project_files(manager, run):
    """Collect published files and interpret them without reattaching a job."""
    record = resolve_record(run, manager.store)
    if record.file_state == RunFileState.POSTPROCESSED:
        return load_project_result(manager, record, allow_unparsed=True)
    # Validate the task metadata, but do not read input files before collection.
    processor = _result_processor_for_record(record)
    record = manager.collect_files(record)
    if record.file_state == RunFileState.POSTPROCESSED:
        return load_project_result(manager, record, allow_unparsed=True)
    if record.file_state != RunFileState.READY:
        raise ProjectResultUnavailableError(
            record, record.file_message or f"file collection ended in {record.file_state.value}"
        )
    return _process_project_record(manager, record, processor)


def retry_project_postprocessing(manager, run):
    """Process prepared or preserved result files locally, without executing the task."""
    record = resolve_record(run, manager.store)
    # Reader construction and file reads happen inside the owned processor.
    return _process_project_record(manager, record, _result_processor_for_record(record))


def _process_project_record(manager, record, processor):
    from .task_result import TaskResult

    record, result = manager.retry_postprocessing(record, processor)
    if isinstance(result, TaskResult):
        result._bind_run_record(record)
    return result


def load_project_result(manager, run, *, allow_unparsed=False, restore_missing=False):
    """Reconstruct a historical TaskResult from a terminal project run.

    With allow_unparsed=True, a verified OUT remains inspectable when a
    recognized native-output error prevents parsing. Unverified or replaced
    historical files and unrelated programming errors never fall back.
    Loading is local-only unless the caller explicitly requests restoration
    of missing captured files.
    """
    record = resolve_record(run, manager.store)
    if record.is_active:
        raise ProjectResultUnavailableError(
            record, f"run files are still active ({record.file_state.value})"
        )

    if restore_missing:
        # Restore every available file independently. Missing auxiliary files do
        # not invalidate a historical result whose primary output is intact.
        record = manager.retrieve_result_files(record)
    processor = _result_processor_for_record(record, allow_unparsed=allow_unparsed)

    try:
        result = read_captured_result(record, processor, primary_only=True)
    except CapturedResultUnavailable as exc:
        raise ProjectResultUnavailableError(record, str(exc)) from exc

    return result if result.run_record is not None else result._bind_run_record(record)
