"""File provenance for path-backed values exposed by calculation results."""

from __future__ import annotations

from pathlib import Path
from dataclasses import replace
from typing import TYPE_CHECKING
import os

from kkrunner.files import FileManifest, FileSpec, FileVersion

if TYPE_CHECKING:
    from .task_result import TaskResult


def result_file_manifest(result: TaskResult) -> FileManifest | None:
    """Return the recorded manifest for either a persistent or a live run."""
    record = result.run_record
    return record.files if record is not None else result.file_manifest


def result_file_version(result: TaskResult, path, *, require_digest=False,
                        original_input=False) -> FileVersion | None:
    """Select the final recorded version, or the original named input's version.

    A collected output supersedes an input at the same path, as in KKRunner
    historical restoration. An explicitly requested original input instead
    requires the submitted bytes. Never adopt current bytes as new history.
    """
    files = result_file_manifest(result)
    if files is None and result.run_record is None:
        return FileVersion.capture(path, strict=require_digest)
    return manifest_file_version(files, path, original_input=original_input)


def manifest_file_version(files, path, *, original_input=False) -> FileVersion | None:
    """Select a recorded identity by pathname and role without filesystem I/O."""
    if files is None or files.outputs.captured_at is None:
        return None
    path = os.path.abspath(os.fspath(path))
    return next((entry.version for entry in files.versioned_entries(original_input=original_input)
                 if entry.local_path == path), None)


def task_file_declarations(result, *, kinds=("input", "cache", "output")):
    """Return resolved task file declarations, if historical input is usable.

    These declarations are expectations, not evidence that a particular output
    was written by the run. Keep the parser's observed file registry separate.
    """
    from ..input_parameters.input_parameters import InputParameters, NATIVE_INPUT_ERRORS, TaskSchemaError

    try:
        parameters = result.input_parameters
    except NATIVE_INPUT_ERRORS:
        return None, {}
    if parameters is None:
        return None, {}

    if not isinstance(parameters, InputParameters):
        return None, {}
    # Historical results may retain an original input schema even when the
    # effective TASK value selects another task. That input is useful for
    # inspection, but its values cannot safely resolve the new task's file
    # declarations. Keep observed output files available independently.
    try:
        return parameters, parameters.file_declarations(str(result.directory), *kinds)
    except TaskSchemaError:
        return parameters, {}



def _result_task(result):
    from ..input_parameters.input_parameters import InputParameters, NATIVE_INPUT_ERRORS
    from ..common.module_registry import RegistryEntryNotFound

    try:
        name = result.task_name
    except NATIVE_INPUT_ERRORS + (ValueError,):
        return None
    try:
        return InputParameters.task_registry[name]
    except RegistryEntryNotFound:
        return None


def match_result_declarations(directory, declarations, paths):
    """Match scientific metadata to already selected paths, without discovery."""
    from kkrunner.files.paths import FileReference

    # Manifest paths are already absolute and normalized. Preserve their order
    # and lexical spelling, including on case-insensitive filesystems.
    paths = {os.fspath(path): path for path in paths}
    for declaration in declarations:
        if not declaration.collect:
            continue
        declared = os.path.abspath(directory / Path(declaration.pathname).expanduser())
        if declaration.kind == "file":
            if declared in paths:
                yield paths[declared], declaration
            continue
        reference = FileReference(declared, pattern=declaration.kind == "pattern",
                                  directory=declaration.kind == "directory")
        for name, path in paths.items():
            if reference.matches(name):
                yield path, declaration


def register_declared_result_files(result, declarations, manifest):
    """Apply task metadata to selected files, preserving native parser entries."""
    from ..result_files import ResultFile

    task = _result_task(result)
    annotate = task.annotate_result_files if task is not None else None
    if not declarations and annotate is None:
        return

    directory = Path(result.directory)
    # Literal expected names are inspectable even when not captured.
    # Patterns, on the other hand, may only use frozen manifest membership.
    captured = tuple(dict.fromkeys(
        [Path(entry.local_path) for entry in manifest.outputs.entries
         if entry.kind == "file" and entry.local_path is not None]
        + [Path(os.path.abspath(directory / Path(declaration.pathname).expanduser()))
           for declaration in declarations if declaration.collect and declaration.kind == "file"]
    ))
    registered = {}
    for option in result.files.items().values():
        path = Path(option.path())
        if path not in registered or (option.file_type and not registered[path].file_type):
            registered[path] = option

    annotations = (annotate(result, captured, declarations) if annotate is not None
                   else match_result_declarations(directory, declarations, captured))
    for path, declaration in annotations:
        file_type = declaration.type.lower() if declaration.type else None
        if file_type and file_type not in ResultFile.definitions:
            file_type = None
        if path in registered:
            option = registered[path]
            # A task-specific format may refine the generic extension type.
            # Preserve a more specific type supplied by the native parser.
            if file_type and (current := option.file_type) != file_type and (
                    not current or current == path.suffix[1:].lower()):
                result.files.set_file_type(option.name, file_type)
            option.scientific |= declaration.scientific
            continue
        key = declaration.result_name or path.name
        if key in result.files:
            candidate = os.path.relpath(path, directory)
            key, index = candidate, 2
            while key in result.files:
                key = f"{candidate} ({index})"
                index += 1
        option = result.files.add_file(key, str(path), file_type)
        option.scientific = declaration.scientific
        registered[path] = option


def import_declarations(result, parameters, declarations):
    """Translate scientific roles into KKRunner declarations, without filesystem I/O."""
    from kkrunner.files.paths import FileReference

    directory = Path(result.directory).expanduser().absolute()

    def absolute(value):
        return os.path.abspath(directory / Path(os.fspath(value)).expanduser())

    output = os.fspath(result.output_file) if result.output_file is not None else None
    from ..input_parameters.task_file import as_file_spec

    # Resolve declaration paths once, before comparing native file references.
    # KKRunner still owns duplicate and role validation.
    def file_spec(declaration):
        spec = as_file_spec(declaration)
        path = absolute(spec.pathname)
        return spec if path == spec.pathname else replace(spec, pathname=path)

    specs = {role: list(map(file_spec, declarations.get(role, ())))
             for role in ("input", "output", "cache")}

    def covers(path, spec):
        return FileReference(spec.pathname, pattern=spec.kind == "pattern",
                             directory=spec.kind == "directory").matches(path)

    def add_reference(path, role, *, explicit=False, kind="file", optional=False):
        if path == output and not explicit:
            return
        declared = specs[role] if explicit else (spec for group in specs.values() for spec in group)
        if not any(covers(path, spec) for spec in declared):
            specs[role].append(FileSpec(path, kind=kind, optional=optional))

    if parameters is not None:
        if potential := parameters.CONTROL.POTFIL():
            add_reference(absolute(potential), "input", explicit=True)
    else:
        task = _result_task(result)
        if task is not None and task.infer_output_files is not None:
            for filename in task.infer_output_files(result):
                add_reference(absolute(filename), "output", optional=True)

    primary = None if result.input_file is None else os.fspath(result.input_file)
    for name, option in result.files.items().items():
        name = str(name).casefold()
        path = option.path()
        if name == "output":
            continue
        if name == "input":
            if primary is None:
                primary = path
            if path == primary:
                continue  # The named primary is already a declaration.
        if name in {"input", "potential", "start_potential", "cluster_potential"}:
            add_reference(path, "input", explicit=True)
        elif name == "sfn" and result.sfn_generated is not None:
            # Native evidence refines the task's provisional SFN cache role.
            # Do not silently override other explicit task declarations.
            cache = [spec for spec in specs["cache"]
                     if spec.kind == "file" and spec.pathname == path]
            if len(cache) == 1:
                specs["cache"].remove(cache[0])
            add_reference(path, "output" if result.sfn_generated else "input", explicit=True)
        elif name in {"taudir", "tau_dir"}:
            # TAUDIR may be a required input rather than a reusable cache.
            add_reference(path, "cache", kind="directory")
        elif path != primary:
            add_reference(path, "input" if name == "sfn" else "output")

    return FileManifest.from_declarations(
        directory=directory, input_file=primary, output_file=output,
        input_files=specs["input"], output_files=specs["output"], cache_files=specs["cache"],
    )


__all__ = ["manifest_file_version", "result_file_version"]
