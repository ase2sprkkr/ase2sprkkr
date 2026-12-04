"""Batch discovery and association of SPR-KKR output files.

The loader owns scientific discovery, parsed-input/potential caches and SCF matching.
KKRunner FileOperations owns short-lived filesystem observations; results
retain the resulting per-file attribution evidence.
"""
from __future__ import annotations

from contextlib import contextmanager
from dataclasses import dataclass
from functools import wraps
from heapq import heapify, heappop
import os
import warnings
from pathlib import Path
from typing import Iterable

from kkrunner.files import FileOperations, FileVersion

from ..input_parameters import input_parameters as input_parameters
from ..input_parameters.input_parameters import NATIVE_INPUT_ERRORS
from .file_provenance import (result_file_manifest, import_declarations,
                              register_declared_result_files, task_file_declarations)
from .output_detection import probe_scf_output
from .result_options import FileAttribution
from .task_result import TaskResult, MissingPotentialError
from ..common.process_output_reader import ProcessExitError


class _FileChangedDuringReadError(RuntimeError):
    """External bytes changed while the loader was reading or associating them."""


_INPUT_DISCOVERY_ERRORS = NATIVE_INPUT_ERRORS + (_FileChangedDuringReadError,)
_POTENTIAL_DISCOVERY_ERRORS = NATIVE_INPUT_ERRORS + (MissingPotentialError,)
_COMPANION_READ_ERRORS = _INPUT_DISCOVERY_ERRORS + (EOFError, ProcessExitError)


def _file_batch(method):
    """Reuse one coherent observation cache across nested loader calls."""

    @wraps(method)
    def wrapped(self, *args, **kwargs):
        with self._filesystem_batch():
            return method(self, *args, **kwargs)

    return wrapped


@dataclass(frozen=True)
class _DirectoryIndex:
    outputs: tuple[Path, ...]
    inputs: tuple[str, ...]


@dataclass(frozen=True)
class LoadFailure:
    path: Path
    error: Exception


@dataclass(frozen=True)
class ResultBatch:
    entries: tuple[tuple[Path, TaskResult], ...]
    failures: tuple[LoadFailure, ...]

    @property
    def results(self):
        return tuple(result for _, result in self.entries)


class ResultLoader:
    """Short-lived, per-instance cache for filesystem result reconstruction.

    Not thread-safe; use one instance per import worker. Recorded versions
    (from a run manifest) and versions first seen during import are distinct.
    """

    def __init__(self, *, file_operations: FileOperations | None = None):
        self.file_operations = file_operations if file_operations is not None else FileOperations()
        self._owns_file_operations = file_operations is None
        self._inputs = {}
        self._directories = None
        self._scf_probes = {}
        self._potentials = {}

    def _parse_input(self, filename, identity):
        path = os.fspath(filename)
        entry = self._inputs.get(path)
        if entry is None or entry[0] != identity:
            try:
                parameters = input_parameters.InputParameters.from_file(path)
            except NATIVE_INPUT_ERRORS as exc:
                parameters = exc
            # Even a failed parse must not adopt a replacement input.
            if not FileVersion(identity).is_current(path):
                raise _FileChangedDuringReadError(f"Native input changed during parsing: {path}")
            self._inputs[path] = (identity, parameters)
        else:
            parameters = entry[1]
        if isinstance(parameters, Exception):
            raise parameters
        # Parameters are mutable; every result receives its own detached copy.
        return parameters.copy(copy_values=True)

    @contextmanager
    def _filesystem_batch(self):
        """Share observations within one operation; callers own injected caches."""
        if self._directories is not None:
            yield
            return
        if self._owns_file_operations:
            self.file_operations.invalidate()
        self._directories = {}
        try:
            yield
        finally:
            self._directories = None

    @classmethod
    def load_directory(cls, directory):
        loader = cls()
        with loader._filesystem_batch():
            return loader.load_files(loader.find_outputs(directory))

    def _directory(self, folder):
        folder = folder.expanduser().resolve()
        if self._directories is not None and folder in self._directories:
            return self._directories[folder]
        # Only candidates need a stat: large run directories may contain
        # many unrelated binary outputs and caches.
        paths = tuple(
            folder / name
            for name in self.file_operations.listdir(folder)
            if Path(name).suffix.casefold() in {".out", ".inp", ".in"}
            and self.file_operations.is_file(folder / name)
        )
        cached = _DirectoryIndex(
            tuple(sorted((p for p in paths if p.suffix.casefold() == ".out"),
                         key=lambda p: (p.name.casefold(), str(p)))),
            tuple(sorted(str(p) for p in paths
                         if p.suffix.casefold() in {".inp", ".in"})),
        )
        if self._directories is not None:
            self._directories[folder] = cached
        return cached

    @_file_batch
    def find_outputs(self, directory):
        """Return only .out paths, in a reproducible order."""
        return self._directory(Path(directory)).outputs

    @_file_batch
    def scf_claims(self, directory, potential):
        """Find SCF .out files that explicitly name this output POTFIL.

        Includes outputs not selected for import, e.g. when loading recents.
        """
        expected = Path(potential).expanduser().resolve()
        found = []
        for output in self.find_outputs(directory):
            try:
                version = self.file_operations.fingerprint(output)
            except OSError:
                continue
            entry = self._scf_probes.get(output)
            if entry is None or entry[0] != version:
                entry = version, probe_scf_output(output, find_potential=True)[1]
                if not FileVersion(version).is_current(output):
                    raise _FileChangedDuringReadError(f"SCF output changed during discovery: {output}")
                self._scf_probes[output] = entry
            if entry[1] is not None and entry[1].resolve() == expected:
                found.append(output)
        return tuple(found)

    def _newest_first(self, paths):
        """Yield unambiguous candidates from one set of observed timestamps."""
        try:
            versions = [(-self.file_operations.fingerprint(p).mtime_ns, p) for p in paths]
        except OSError:
            return
        heapify(versions)
        while versions:
            timestamp, path = heappop(versions)
            if versions and versions[0][0] == timestamp:
                return  # Tied mtimes are insufficient provenance.
            yield path

    def _discover_input(self, result):
        """Attach the native input and its own parsed data to a result.

        Directory traversal and parsed-input reuse belong to this loader.
        The result retains only a registered file and independent parameters,
        never a reference back to the loader or its caches.
        """
        manifest = result_file_manifest(result)
        if manifest is not None or result.run_record is not None:
            # A tracked run has exactly one authoritative native input.
            # Do not search the directory when it is missing or overwritten.
            filename = manifest.input_path if manifest is not None else None
            if filename is not None and (
                    "input" not in result.files or result.path_to("input") != os.fspath(filename)):
                result.files.add_file("input", filename)
            # Captured result parameters are supplied or lazily resolved from
            # the already selected input by the reader. Association must not
            # start another native-input parse.
            return
        if result.known_input_parameters is not None:
            return
        explicit = "input" in result.files
        if explicit:
            item = result.files["input"]
            identity = item._require_current_fingerprint(required=False)
            filename = item.path()
        else:
            if result.output_file is None:
                return
            try:
                candidates = self._directory(Path(result.directory)).inputs
            except (OSError, ValueError):
                return
            stem = Path(os.fspath(result.output_file)).stem
            for suffix in (".inp", ".in"):
                filename = str(Path(result.directory) / (stem + suffix))
                if filename in candidates:
                    break
            else:
                if len(candidates) != 1:
                    return
                filename = candidates[0]
            identity = result._observe_file(filename)
        if identity is None:
            return
        try:
            parameters = self._parse_input(filename, identity)
        except NATIVE_INPUT_ERRORS:
            # An explicitly named invalid input remains registered for inspection.
            # A changed observation, unlike invalid syntax, cannot become new history.
            return
        if not explicit:
            task = parameters.task_name
            if result._task_name is not None and task != result._task_name.upper():
                # Native TASK can identify a shared schema (e.g. BSF).
                if ("TASK" not in parameters or "TASK" not in parameters.TASK
                        or parameters.TASK.TASK() != result._task_name.upper()):
                    return
            if task is not None:
                result._task_name = task.lower()
            item = result.files.add_file("input", filename)
        result.input_file = item.path()
        result.input_parameters = parameters
        item.set_attribution(FileAttribution.LIKELY, observed_version=FileVersion(identity))

    def _expected_files(self, result):
        """Add named inputs/outputs even if a physical file is missing."""
        from .output_only_result import OutputOnlyResult

        # An unparseable historical stdout deliberately exposes no inferred
        # scientific inputs; preserve that conservative fallback contract.
        if isinstance(result, OutputOnlyResult):
            return
        try:
            name = ("converged" if result.produces_potential else
                    "cluster_potential" if result.is_embedded else "potential")
            if name not in result.files and (potential := result.potential_filename):
                result.files.add_file(name, potential)
        except _POTENTIAL_DISCOVERY_ERRORS:
            # No POTFIL or an invalid external input does not invalidate OUT.
            return

    def _assemble(self, result, *, output_version=None):
        """Capture a result whose native input selection is already complete."""
        if result_file_manifest(result) is not None:
            return result
        self._expected_files(result)
        if result.run_record is not None:
            return result  # A tracked result without a manifest cannot adopt external bytes.
        from kkrunner.files.availability import capture_local_manifest, materialize_local_manifest

        parameters, declarations = task_file_declarations(result)
        selection = import_declarations(result, parameters, declarations)
        output = Path(selection.outputs.stdout.local_path) if selection.outputs.stdout is not None else None
        versions = {output: output_version} if output is not None and output_version is not None else {}
        excluded = set()
        for item in result.files.items().values():
            path = Path(item.path())
            if item._rejected_attribution():
                excluded.add(path)
            observed = item.observed_version
            if observed is None:
                continue
            previous = versions.get(path)
            if previous is not None and not (
                    previous.matches(observed) or observed.matches(previous)):
                raise _FileChangedDuringReadError(f"Conflicting observations after parsing: {path}")
            if previous is None or previous.digest is None:
                versions[path] = observed
        excluded.update(path for path, version in versions.items()
                        if version.fingerprint is None and version.digest is None)

        if output is not None and result.produces_potential and "converged" in result.files:
            # Only scientific ownership needs selected membership before capture.
            selection = materialize_local_manifest(selection, require_outputs=result.return_code == 0,
                                                   directory=result.directory)
            self._attribute_converged(result, output, selection, excluded)
        try:
            manifest = capture_local_manifest(selection, versions=versions, excluded=excluded,
                                              require_outputs=result.return_code == 0, directory=result.directory)
        except OSError as exc:
            raise _FileChangedDuringReadError(f"File changed after parsing or could not be captured: {exc}") from exc
        for entry in manifest.versioned_entries():
            versions.pop(Path(entry.local_path), None)
        for path, observed in versions.items():
            if (observed.fingerprint is not None or observed.digest is not None) and not observed.is_current(path):
                raise _FileChangedDuringReadError(f"File changed after parsing: {path}")
        register_declared_result_files(result, declarations.get("output", ()), manifest)
        for item in result.files.items().values():
            if item.observed_version is not None:
                attribution, evidence = item._rejected_attribution() or (FileAttribution.UNKNOWN, None)
                item.set_attribution(attribution, evidence=evidence, attributed_to=item.attributed_to)
        result.file_manifest = manifest
        result._imported_manifest = True
        if message := manifest.outputs.availability_message:
            warnings.warn(message, RuntimeWarning, stacklevel=2)
        return result

    def _attribute_converged(self, result, output, selection, excluded):
        """Refine scientific ownership using the already selected file membership."""
        item = result.files["converged"]
        path = Path(os.path.abspath(item.path()))
        if path in excluded or not any(
                entry.local_path == str(path) and entry.kind == "file"
                and entry.availability_state == "available"
                for entry in (*selection.inputs, *selection.outputs.entries)):
            return
        try:
            candidates = set(self.scf_claims(output.parent, path))
            candidates.add(output)
            newest = next(self._newest_first(candidates), None)
        except _FileChangedDuringReadError:
            newest = None
        if newest == output:
            return  # Successful capture supplies the positive evidence.
        status, evidence = (
            (FileAttribution.UNKNOWN, "scf_mtime_tie_or_unreadable") if newest is None else
            (FileAttribution.NOT_THIS_RESULT, "newer_scf_stdout")
        )
        item.set_attribution(status, evidence=evidence, attributed_to=newest,
                             observed_version=item.observed_version)
        excluded.add(path)

    @_file_batch
    def associate_result(self, result: TaskResult, *, output_version=None) -> TaskResult:
        """Explicitly assemble a parsed result from its own file references."""
        self._discover_input(result)
        return self._assemble(result, output_version=output_version)

    @_file_batch
    def load_file(self, file):
        path = Path(file).expanduser().resolve()
        version = self.file_operations.fingerprint(path, refresh=True)
        result = TaskResult._parse_file(path, on_files_parsed=self._discover_input)
        if result.output_file is None or Path(result.output_file) != path:
            raise ValueError("Parsed result must refer to the selected OUT")
        return self._assemble(result, output_version=FileVersion(version))

    def load_captured_import(self, files):
        """Inspect an existing external snapshot, without execution provenance."""
        from kkrunner.runs.processing import read_captured_files

        def read(input_file):
            return TaskResult._parse_file(
                files.outputs.stdout.local_path, file_manifest=files, input_file=input_file,
            )

        return read_captured_files(files, read, primary_only=True)

    @_file_batch
    def load_files(self, paths: Iterable[str | os.PathLike]):
        entries, failures = [], []
        for value in paths:
            path = Path(value).expanduser().resolve()
            try:
                entries.append((path, self.load_file(path)))
            except Exception as exc:
                failures.append(LoadFailure(path, exc))
        return ResultBatch(tuple(entries), tuple(failures))

    @_file_batch
    def companion_scf(self, result):
        """Find the latest parseable SCF actually producing this input POTFIL.

        The cheap header probe is only a prefilter: a parsed SCF may disagree
        with it, or fail to parse. Such a candidate must not be returned, and
        must not prevent trying the next older unambiguous candidate.
        """
        if result.produces_potential or result.output_file is None:
            return None
        try:
            source = Path(result.output_file).resolve()
            potential = Path(result.potential_filename).resolve()
            claims = self.scf_claims(source.parent, potential)
        except _POTENTIAL_DISCOVERY_ERRORS + (_FileChangedDuringReadError,):
            return None
        for match in self._newest_first(claims):
            try:
                companion = self.load_file(match)
            except _COMPANION_READ_ERRORS:
                # An unreadable external candidate cannot block older ones.
                continue
            if not companion.produces_potential:
                continue
            try:
                declared = Path(companion.potential_filename).resolve()
            except _POTENTIAL_DISCOVERY_ERRORS:
                continue
            if declared != potential:
                continue
            if "converged" in companion.files:
                registered = Path(companion.path_to("converged")).resolve()
                if registered != potential:
                    continue
            return companion
        return None

    def potential(self, filename, *, host=None, fingerprints=None):
        """Share native potentials by source identity, without result-specific interpretation."""
        if fingerprints is None:
            fingerprints = (self.file_operations.fingerprint(Path(filename).expanduser(), refresh=True),
                            self.file_operations.fingerprint(Path(host).expanduser(), refresh=True) if host is not None else None)
        return _read_potential(filename, host, fingerprints, self._potentials)


def _read_potential(filename, host, fingerprints, cache, *, shared=True):
    """Read and reconstruct one native potential, sharing host parses by identity."""
    from ..potentials.potential_base import Potential, require_unchanged_potential
    from ..potentials.cluster_potentials import ClusterPotential

    path = Path(filename).expanduser()
    host_path = Path(host).expanduser() if host is not None else None
    key = (path.resolve(), host_path.resolve() if host_path is not None else None) if shared else None
    entry = cache.get(key) if shared else None
    if entry is not None and entry[0] == fingerprints:
        return entry[1]  # No native read or reconstruction to verify.
    host_pot = (_read_potential(host_path, None, (fingerprints[1], None), cache)
                if host_path is not None else None)
    cls = ClusterPotential if host_path is not None else Potential
    potential = cls.from_file(path, atoms=False, host=host_pot)
    potential.atoms  # Verify after reconstruction, not just after parsing.
    for source, version in zip((path, host_path), fingerprints):
        if version is not None:
            require_unchanged_potential(source, version)
    if shared:
        cache[key] = fingerprints, potential
    return potential
