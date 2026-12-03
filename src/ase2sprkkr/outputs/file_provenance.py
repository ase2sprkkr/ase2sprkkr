"""File provenance for path-backed values exposed by calculation results."""

from __future__ import annotations

from pathlib import Path
from dataclasses import replace
from typing import TYPE_CHECKING
import os
import stat

from kkrunner.files import FileManifest, FileSpec, FileVersion, FileVersionCaptureError
from kkrunner.files.paths import FileReference, normalized_local_path

if TYPE_CHECKING:
    from .task_result import TaskResult


def result_file_manifest(result: TaskResult | None) -> FileManifest | None:
    """Return the owning result's recorded manifest, if any."""
    if result is not None:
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


def manifest_file_version(files, path, *, original_input=False, include_cache=False) -> FileVersion | None:
    """Select a recorded identity by pathname and role without filesystem I/O."""
    if files is None or files.outputs.captured_at is None:
        return None
    path = normalized_local_path(path)
    version = next((entry.version for entry in files.versioned_entries(original_input=original_input)
                    if entry.local_path == path), None)
    if version is not None or original_input or not include_cache:
        return version
    # A caller requesting an explicitly registered SFN may use its recorded
    # cache identity. Cache membership alone is not scientific provenance.
    return next((entry.version for entry in files.outputs.caches
                 if entry.local_path == path and entry.availability_state == "available"), None)


def observe_regular_file(path, expected):
    """Observe the selected identity once, returning a regular-file fingerprint or failure reason."""
    if expected is not None and expected.fingerprint is not None and not stat.S_ISREG(expected.fingerprint.mode):
        return None, "not_regular_file"
    try:
        fingerprint = FileVersion.capture(
            path, expected=expected, digest=expected is not None and expected.digest is not None,
        ).fingerprint
    except FileNotFoundError:
        return None, "recorded_file_missing"
    except FileVersionCaptureError:
        return None, "recorded_version_changed"
    except OSError:
        return None, "recorded_file_unavailable"
    return (fingerprint, None) if fingerprint is not None and stat.S_ISREG(fingerprint.mode) else (None, "missing")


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
    # Manifest paths are already absolute and normalized. Preserve their order
    # and lexical spelling, including on case-insensitive filesystems.
    paths = {os.fspath(path): path for path in paths}
    for declaration in declarations:
        if not declaration.collect:
            continue
        declared = normalized_local_path(declaration.pathname, directory)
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
    # Missing manifest members remain inspectable, but declarations alone
    # cannot introduce a new member of an already selected result.
    captured = {}
    for entry in manifest.outputs.entries:
        if entry.kind == "file" and entry.local_path is not None:
            path = Path(entry.local_path)
            captured[path] = (captured.get(path, False) or entry.version is not None
                              or entry.availability_state == "available")
    observed = tuple(path for path, present in captured.items() if present)
    registered = {}
    for option in result.files.items().values():
        path = Path(option.path())
        if path not in registered or (option.file_type and not registered[path].file_type):
            registered[path] = option

    annotations = (annotate(result, observed, declarations) if annotate is not None
                   else match_result_declarations(directory, declarations, captured))
    for path, declaration in annotations:
        if declaration.optional and not captured.get(path) and path not in registered:
            continue
        file_type = declaration.type.lower() if declaration.type else None
        if file_type and file_type not in ResultFile.definitions:
            file_type = None
        if path in registered:
            option = registered[path]
            # A task-specific format may refine the generic extension type.
            # Preserve a more specific type supplied by the native parser.
            if file_type and (current := option.file_type) != file_type and (
                    not current or current == path.suffix[1:].lower()):
                option.file_type = file_type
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
    directory = normalized_local_path(result.directory)

    output = os.fspath(result.output_file) if result.output_file is not None else None
    from ..input_parameters.task_file import as_file_spec

    # Resolve declaration paths once, before comparing native file references.
    # KKRunner still owns duplicate and role validation.
    def file_spec(declaration):
        spec = as_file_spec(declaration)
        path = normalized_local_path(spec.pathname, directory)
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
            add_reference(normalized_local_path(potential, directory), "input", explicit=True)
    else:
        task = _result_task(result)
        if task is not None and task.infer_output_files is not None:
            for filename in task.infer_output_files(result):
                add_reference(normalized_local_path(filename, directory), "output", optional=True)

    primary = None if result.input_file is None else os.fspath(result.input_file)
    input_roles = {"input", "potential", "start_potential", "cluster_potential"}
    native_roles = input_roles | {"sfn", "taudir", "tau_dir"}
    # Recognize native roles before generic aliases, regardless of parser order.
    for name, option in sorted(result.files.items().items(),
                               key=lambda pair: str(pair[0]).casefold() not in native_roles):
        name = str(name).casefold()
        path = option.path()
        if name == "output":
            continue
        if name == "input":
            if primary is None:
                primary = path
            if path == primary:
                continue  # The named primary is already a declaration.
        if name in input_roles:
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
