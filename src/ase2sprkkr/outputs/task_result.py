"""This module contains classes used by parsers of SPR-KKR output files."""

import os
import stat
from enum import Enum
from ..common.decorators import cached_property, maybeclassmethod
from ..common.file_utils import filename_from_file
from ..potentials.potentials import Potential
from kkrunner.files import FileVersion
from ..input_parameters import input_parameters as input_parameters
from .result_options import OutputFileOption, create_files_section


class MissingPotentialError(ValueError):
    """No required potential filename is available in this result's input or OUT."""


class OutputMatch(Enum):
    """Strength of a reader's legacy fingerprint (when TASK is not explicit).

    Readers may also return bool for backward compatibility: True means YES,
    False means NO. MAYBE is a weaker hint used only when no YES is found.
    """

    NO = "no"
    MAYBE = "maybe"
    YES = "yes"


def run_result_version(record):
    """Identify the immutable capture, independently of lifecycle and availability."""
    return record.key, record.created_at, record.files.outputs.captured_at, record.return_code


class TaskResult:
    """A base class for a result of a runned task (kkrscf executable)"""

    produces_potential = False
    """Whether this result produces a new potential usable by later tasks."""

    sfn_generated = None
    """Whether this calculation generated rather than reused its SFN file."""

    def __init__(
        self,
        input_parameters,
        calculator,
        directory,
        output_file=None,
        input_file=None,
        task_name=None,
    ):
        self._workspace = None
        self._host_potential = None
        self.run_record = None
        self.file_manifest = None
        self._imported_manifest = False
        self.return_code = None
        if input_parameters is not None:
            self.input_parameters = input_parameters
        self._calculator = calculator
        self._task_name = (
            str(task_name).strip().lower() if task_name is not None else None
        )
        self.files = create_files_section(self)
        self._directory = filename_from_file(directory, None, realpath=True)

        output_filename = filename_from_file(output_file, None)
        if output_filename is not None:
            if self._directory is None and os.path.isabs(output_filename):
                self._directory = os.path.dirname(output_filename)
            self.files.add_file("output", output_filename)

        input_filename = filename_from_file(input_file, None)
        self.input_file = self.files.add_file("input", input_filename)() if input_filename is not None else None

    def _bind_run_record(self, record):
        """Bind committed provenance; return_code remains the parser's exit status."""
        self.run_record, self.file_manifest = record, None
        return self

    @property
    def native_result_version(self):
        """Parsed evidence, not a live filesystem or native-state observation.

        Lifecycle refinements do not invalidate the captured parse. The
        parser's exit code must still match the committed record.
        """
        record = self.run_record
        if record is not None and self.return_code == record.return_code:
            return run_result_version(record)

    def captured_sources_are_current(self):
        """Check only the recorded OUT and the input actually selected for parsing."""
        from .file_provenance import result_file_manifest
        from .output_only_result import OutputOnlyResult
        from kkrunner.files.versions import current_input_file

        manifest = result_file_manifest(self)
        return (manifest is not None and "output" in self.files and self.files["output"].is_current()
                and (isinstance(self, OutputOnlyResult) or
                     current_input_file(manifest) == (None if self.input_file is None
                                                      else os.fspath(self.input_file))))

    def _own_workspace(self, workspace):
        """Keep application-owned temporary files until this result is released."""
        from weakref import finalize

        self._workspace = finalize(self, workspace.close)

    def close(self):
        """Release temporary files owned by this result, if any.

        Persistent paths are never removed. Lazy file-backed result access
        must finish before closing the result.
        """
        if self._workspace is not None:
            self._workspace()

    @cached_property
    def directory(self):
        return self._directory or os.getcwd()

    @property
    def output_file(self):
        """The registered main OUT, including for results assembled manually."""
        return self.files["output"]() if "output" in self.files else None

    def path_to(self, file):
        """return full path to a given file

        ..doctest::
        >>> t = TaskResult(None, None, "/example")
        >>> t.files.add_file("input", "input.txt")
        <Option input of type String with value = input.txt>
        >>> t.path_to("input")
        '/example/input.txt'
        """
        return self.files[file].path()

    @property
    def task_name(self):
        if self._task_name is not None:
            return self._task_name
        parameters = self.input_parameters
        task = parameters.task_definition if parameters is not None else None
        if task is None:
            raise ValueError("Cannot determine the task of this result from its input")
        return str(task.name).strip().lower()

    @cached_property
    def input_parameters(self):
        source = self.input_parameters_file
        if source is None:
            return None
        # Parsing a registered input is independent of import caches.
        # Explicit input errors stay observable to the caller.
        return input_parameters.InputParameters.from_file(source)

    @property
    def known_input_parameters(self):
        """Already available parameters, without reading the native input file."""
        return vars(self).get("input_parameters")

    @property
    def input_parameters_file(self):
        """Registered input path. Native-input discovery belongs to ResultLoader."""
        if "input" not in self.files:
            return None
        option = self.files["input"]
        return option.path() if option.is_current() else None

    @property
    def is_embedded(self):
        """Whether the run uses a separate cluster potential."""
        parameters = self.input_parameters
        return parameters is not None and parameters.cluster_type == "embedded"

    @cached_property
    def host_potential_filename(self):
        """Host POTFIL referenced by a cluster calculation."""
        parameters = self.input_parameters
        filename = parameters.CONTROL.POTFIL() if parameters is not None else None
        if not filename:
            raise MissingPotentialError("An embedded calculation needs a host POTFIL")
        return os.path.join(self.directory, os.fspath(filename))

    def _input_potential_filename(self):
        """Native POTFIL used as input, independent of any produced file."""
        parameters = self.input_parameters
        control = parameters.CONTROL if parameters is not None and "CONTROL" in parameters else None
        potfil = control.POTFIL() if control is not None and "POTFIL" in control else None
        if self.is_embedded:
            potfil = parameters.CONTROL.POTFIL_CLU()
            if not potfil:
                raise MissingPotentialError("Embedded results require CONTROL.POTFIL_CLU")
        if not potfil:
            potfil = self.files["potential"]() if "potential" in self.files else None
        if not potfil:
            raise MissingPotentialError("Please set CONTROL.POTFIL of the input_parameters to read the potential")
        if self.directory:
            potfil = os.path.join(self.directory, potfil)
        return potfil

    @cached_property
    def potential_filename(self):
        """Potential representing this result, not necessarily its input."""
        if self.produces_potential and "converged" in self.files:
            return self.path_to("converged")
        return self._input_potential_filename()

    @property
    def potential_dependencies(self):
        """Other source potentials required to reconstruct this result.

        The primary potential is :attr:`potential_filename`. An embedded
        calculation also depends on its separate periodic host.
        """
        return (self.host_potential_filename,) if self.is_embedded else ()

    def _interpret_potential(self, potential):
        return potential

    def _load_potential(self, filename, *, loader=None, original_input=False):
        """Read a potential and verify the selected native sources around the read."""
        host = self.host_potential_filename if self.is_embedded else None

        primary = self.require_current_file(filename, original_input=original_input)
        host_version = self.require_current_file(host, original_input=True) if host is not None else None
        if loader is not None:
            potential = loader.potential(filename, host=host, fingerprints=(primary, host_version))
        elif host is None:
            potential = Potential.from_file(filename)
        else:
            from ..potentials.cluster_potentials import ClusterPotential
            cached = self._host_potential
            if cached is None or cached[0] != host_version:
                cached = self._host_potential = (
                    host_version, Potential.from_file(host, check_file_unchanged=host_version))
            potential = ClusterPotential.from_file(filename, host=cached[1])
        if not original_input:
            potential = self._interpret_potential(potential)
        potential.atoms  # Complete reconstruction before verifying the sources.
        for path, fingerprint in ((filename, primary), (host, host_version)):
            if fingerprint is not None and not FileVersion(fingerprint).is_current(path):
                raise OSError(f"Result file changed during potential read: {path}")
        return potential

    @cached_property
    def potential(self):
        """Scientifically interpreted potential belonging to this result."""
        return self._load_potential(self.potential_filename)

    def get_atoms(self, *, loader=None):
        """Return this result's atoms, optionally sharing raw parses via loader.

        Passing a loader changes performance, never scientific interpretation.
        The loader is not retained on the result.
        """
        potential = self.potential if loader is None else self._load_potential(self.potential_filename, loader=loader)
        return potential.atoms

    @property
    def any_potential(self):
        """Return the parsed potential (SCF then try output and then input) """
        try:
            return self.potential
        except (AttributeError, KeyError, OSError, ValueError):
            return None

    def _file_options(self, path):
        """All registered roles of one path; each retains its own attribution."""
        requested = os.path.abspath(os.fspath(path))
        return tuple(
            option for option in self.files.items().values()
            if option.path() == requested
        )

    def _observe_file(self, path, *, original_input=False):
        """Return the usable current fingerprint, retaining each role's attribution."""
        from .file_provenance import result_file_manifest, manifest_file_version

        manifest = result_file_manifest(self)
        recorded = manifest is not None or self.run_record is not None
        if not (original_input and recorded):
            options = self._file_options(path)
            if options:
                fingerprints = {option._assess_file()[2] for option in options}
                return next(iter(fingerprints)) if len(fingerprints) == 1 else None
        version = manifest_file_version(manifest, path, original_input=original_input)
        if recorded and version is None:
            return None
        try:
            observed = FileVersion.capture(path, expected=version, digest=version is not None and version.digest is not None)
        except OSError:
            return None
        fingerprint = observed.fingerprint
        return fingerprint if fingerprint is not None and stat.S_ISREG(fingerprint.mode) else None

    def file_is_current(self, path, *, original_input=False):
        """Whether the current contents can be used by this result."""
        return self._observe_file(path, original_input=original_input) is not None

    def require_current_file(self, path, *, original_input=False):
        """Validate the selected file role and return its current fingerprint."""
        fingerprint = self._observe_file(path, original_input=original_input)
        if fingerprint is None:
            raise OSError(f"Result file is missing, overwritten, or not attributed: {path}")
        return fingerprint

    def parse_result_file(self, file, potential=None):
        """Parse a registered structured result file in this calculation context."""

        from ..result_files import read_plottable_file

        if not isinstance(file, OutputFileOption) or file._container.result is not self:
            raise ValueError("A parsed result file must belong to this TaskResult")
        path = file.require_current()
        # An associated result provides the authoritative potential lazily.
        # Merely asking for its filename must not parse the potential either.
        return read_plottable_file(
            path,
            try_only=file.file_type,
            potential=potential,
            potential_source=self if potential is None else None,
        )

    def new_task(self, task):
        """Create a fresh calculator for *task* using values from this result."""
        from ..input_parameters.task_definition import TaskDefinition
        from ..sprkkr.calculator import SPRKKR

        task = (
            task
            if isinstance(task, TaskDefinition)
            else input_parameters.InputParameters.task_registry[task]
        )
        parameters = (
            input_parameters.InputParameters.input_parameters_registry.create_from_result(
                task, self
            )
        )
        return SPRKKR(
            potential=self.potential if self.is_embedded else self.potential_filename,
            input_parameters=parameters,
        )

    def complete(self, error, return_code):
        self.error = error
        self.return_code = return_code

    @property
    def atoms(self):
        return self.get_atoms()

    @property
    def output_values(self):
        """Files and other values exposed as the public result summary."""
        return self._ordered_output_files()

    @property
    def result_values(self):
        """Registered scientific outputs, without reinterpreting task declarations."""
        return {name: value for name, value in self.files.items().items()
                if value.scientific}

    def _ordered_output_files(self):
        """Put actual result files first; omit internal, untyped task caches."""
        from .file_provenance import result_file_manifest

        manifest = result_file_manifest(self)
        cache_paths = {entry.local_path for entry in manifest.outputs.caches} if manifest else set()
        task_files, other_files = {}, {}
        for name, value in self.files.items().items():
            if value.file_type:
                task_files[name] = value
            elif name.casefold() not in {"taudir", "tau_dir"} and value.path() not in cache_paths:
                other_files[name] = value
        task_files.update(other_files)
        return task_files

    @classmethod
    def from_file(cls, file):
        """Load a standalone output through a fresh import context."""
        from .result_loader import ResultLoader

        return ResultLoader().load_file(file)

    @classmethod
    def _parse_file(cls, file, *, on_files_parsed=None, file_manifest=None, input_file=None):
        """Parse stdout, optionally resolving inputs before finalization."""
        from .reader_registry import reader_registry

        filename = os.fspath(file)
        if file_manifest is not None or input_file is not None:
            task = reader_registry.detect(filename, input_candidates=(input_file,) if input_file is not None else ())
        else:
            task = reader_registry.detect(filename)
        reader_class = reader_registry.class_for_task_name(task)
        reader = reader_class(
            None,
            None,
            os.path.dirname(filename),
            task_name=task,
        )
        return reader.read_from_file(filename, on_files_parsed=on_files_parsed,
                                     file_manifest=file_manifest, input_file=input_file,
                                     imported_manifest=file_manifest is not None)

    @classmethod
    def from_run(cls, run, manager=None, *, allow_unparsed=False, restore_missing=True):
        """Load a persisted run using an execution manager.

        With no manager, use the shared default project-run store. The
        manager retrieves missing files unless restore_missing is False,
        and checks their saved fingerprints.
        """
        if manager is None:
            from ase2sprkkr.sprkkr.projects import project_execution_manager

            manager = project_execution_manager()
        from .project_results import load_project_result
        return load_project_result(
            manager, run, allow_unparsed=allow_unparsed, restore_missing=restore_missing,
        )


class KkrOutputReader:
    """Parse SPR-KKR output streams into a TaskResult.

    Execution is handled by :mod:`kkrunner`; this class owns only
    task-specific parsing and result construction.
    """

    def __init__(
        self,
        input_parameters,
        calculator,
        directory,
        print_info=False,
        task_name=None,
        on_info=None,
    ):
        self.input_parameters = input_parameters
        self.calculator = calculator
        self.directory = directory
        if task_name is None and input_parameters is not None:
            task = input_parameters.task_definition
            task_name = task.name if task is not None else None
        self.task_name = task_name
        self.parser = self.parser_class(print_info=print_info, on_info=on_info)

    @classmethod
    def matches_output(cls, output):
        """Return True/False or OutputMatch.MAYBE for a legacy stdout fingerprint."""
        return False

    def create_result(self, output_file, input_file=None):
        """Create the TaskResult before parsing starts."""
        return self.result_class(
            self.input_parameters,
            self.calculator,
            self.directory,
            output_file=output_file,
            input_file=input_file,
            task_name=self.task_name,
        )

    @maybeclassmethod
    def read_from_file(self, cls, output, error=None, return_code=None, input_file=None, directory=None, *, file_manifest=None, on_files_parsed=None, imported_manifest=False):
        """Parse output of an already finished SPR-KKR calculation."""
        if self is None:
            self = cls(None, None, directory)
        standalone_loader = None
        result = self.create_result(output, input_file)
        if on_files_parsed is None and file_manifest is None:
            from .result_loader import ResultLoader

            standalone_loader = ResultLoader()
            on_files_parsed = standalone_loader._discover_input
        result.file_manifest = file_manifest
        result._imported_manifest = imported_manifest
        if file_manifest is not None and input_file is None and self.input_parameters is None:
            # Do not read an original input not selected for this parse.
            result.input_parameters = None
        output_source = output if hasattr(output, "read") else result.path_to("output")
        output_version = None
        if standalone_loader is not None and result.output_file is not None:
            from kkrunner.files import FileVersion

            output_version = FileVersion.capture(result.path_to("output"), digest=False)

        if on_files_parsed is not None:
            self.parser._on_files_parsed = on_files_parsed
        try:
            _parsed_output, parsed_error, parsed_return_code = self.parser.read_from_file(
                output_source, error, [result], return_code
            )
        finally:
            if on_files_parsed is not None:
                del self.parser._on_files_parsed
        result.complete(parsed_error, parsed_return_code)
        if file_manifest is not None and file_manifest.input_path is not None:
            # Register missing original input for inspection only, after the
            # parser has finished using the selected input (or none).
            if "input" not in result.files:
                result.files.add_file("input", file_manifest.input_path)
        if standalone_loader is not None:
            return standalone_loader._assemble(result, output_version=output_version)
        if file_manifest is not None:
            from .file_provenance import register_declared_result_files, task_file_declarations

            _, declarations = task_file_declarations(result, kinds=("output",))
            register_declared_result_files(result, declarations.get("output", ()), file_manifest)
        return result
