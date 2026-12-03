"""Option and section types used to expose task results."""

import os
import platform
import shutil
import subprocess
import functools
from contextlib import contextmanager
from enum import Enum, auto
from typing import Any, Tuple

from kkrunner.files import FileVersion

from ..common.container_definitions import SectionDefinition
from ..common.generated_configuration_definitions import GeneratedValueDefinition
from ..common.options import Option
from ..common.configuration_containers import Section
from ..common.file_utils import FilePath
from ..common.value_definitions import ValueDefinition
from ..common.warnings import ValidationResult
from ..result_files import ResultFile, read_plottable_file
from .file_provenance import manifest_file_version, observe_regular_file, result_file_manifest


def _open_system_path(path):
    """Open a local path with the OS default application, without blocking."""
    path = os.fspath(path)
    system = platform.system()
    if system == "Windows":
        os.startfile(path)
    else:
        command = ["open" if system == "Darwin" else "xdg-open", path]
        subprocess.Popen(
            command,
            stdout=subprocess.DEVNULL,
            # Keep stderr connected to the shell: xdg-open/open may report
            # asynchronous failures after Popen has returned.
            start_new_session=True,
        )


class OutputOption(Option):
    @property
    def display_name(self):
        return self._definition.display_name

    def value_label(self):
        return self()

    def actions(self):
        return ("plot",) if self._definition.plot else ()


class DataOutputOption(OutputOption):
    def value_label(self):
        return "<data...>"

    def actions(self):
        return ("data",)

    def data(self):
        return self()


class FileAttribution(Enum):
    """How confidently these bytes belong to this particular calculation.

    Capturing a current file during import is not evidence of its original
    contents. This relation is owned by each result-file item.
    """

    UNKNOWN = auto()
    NOT_THIS_RESULT = auto()
    LIKELY = auto()
    VERIFIED = auto()


class OutputFileOption(OutputOption):
    scientific = False

    def __init__(self, definition, container=None, value=None):
        super().__init__(definition, container, value)
        self.clear_attribution()

    _FILE_DISPLAY_NAMES = {
        "output": "Output file",
        "input": "Input file",
        "potential": "Potential file",
        "converged": "Converged potential file",
        "sfn": "Shape functions (SFN)",
        "dos": "Density of states (DOS)",
        "bloch-sf": "Bloch spectral function (BSF)",
        "spc": "Photoemission spectrum",
        "jxc": "Exchange couplings",
        "dij": "Exchange tensors",
        "dmi": "Dzyaloshinskii–Moriya vectors",
    }

    _TYPE_DISPLAY_NAMES = {
        "dos": "Density of states (DOS)",
        "bsf": "Bloch spectral function (BSF)",
        "spc": "Photoemission spectrum",
        "jxc": "Exchange-interaction data",
        "rat": "X-ray spectroscopy data",
        "sfn": "Shape functions (SFN)",
        "agr": "Grace plot (AGR)",
    }

    _FILE_INFO = {
        "output": "Main text output produced by SPR-KKR.",
        "input": "Input parameters used for this calculation.",
        "potential": "Potential used as input for this calculation.",
        "converged": "Potential produced by the converged SCF calculation.",
        "sfn": "Shape-function data used by a full-potential calculation.",
        "agr": "Grace plot project containing one or more datasets.",
    }

    _TYPE_INFO = {
        "dos": "Density-of-states data produced by the calculation.",
        "bsf": "Bloch spectral-function data produced by the calculation.",
        "spc": "Photoemission spectrum data produced by the calculation.",
        "jxc": "Exchange-interaction data produced by the calculation.",
        "rat": "X-ray spectroscopy data produced by the calculation.",
        "sfn": "Shape-function data used by a full-potential calculation.",
    }

    @property
    def info(self):
        return (
            self._TYPE_INFO.get(self.file_type)
            or self._FILE_INFO.get(self.name.casefold())
            or f"File produced or used by the calculation: {self.name}."
        )

    @property
    def display_name(self):
        return (
            self._FILE_DISPLAY_NAMES.get(self.name.casefold())
            or self._TYPE_DISPLAY_NAMES.get(self.file_type)
            or self.name
        )

    class Change(Option.Change):
        """Rollback file evidence together with the staged pathname."""

        def __init__(self, option):
            super().__init__(option)
            self.evidence = option._file_evidence

        def rollback(self):
            super().rollback()
            self.option._file_evidence = self.evidence

    def stage(self, transaction, value, **kwargs):
        """Invalidate evidence on every pathname change, including bulk edits."""
        previous = self()
        changed = super().stage(transaction, value, **kwargs)
        if previous != self():
            self.clear_attribution()
        return changed

    def _rejected_attribution(self):
        attribution, evidence, _, _ = self._file_evidence
        if attribution is FileAttribution.NOT_THIS_RESULT:
            return attribution, evidence
        if evidence == "scf_mtime_tie_or_unreadable":
            return FileAttribution.UNKNOWN, evidence
        return None

    def _assess_file(self):
        """Return attribution, evidence and the usable current fingerprint."""
        owner = self._container.result
        manifest = result_file_manifest(owner)
        recorded = self._version_from_manifest(manifest)
        original, evidence, observed, _ = self._file_evidence
        rejected = self._rejected_attribution()
        if recorded is None:
            if rejected:
                return (*rejected, None)
            if manifest is not None or (owner is not None and owner.run_record is not None):
                return FileAttribution.UNKNOWN, "not_in_manifest", None

        expected = recorded if recorded is not None else observed
        fingerprint, reason = observe_regular_file(self.path(), expected)
        if fingerprint is not None:
            if recorded is None:
                return (FileAttribution.LIKELY if original is FileAttribution.VERIFIED else original,
                        evidence, fingerprint)
            if recorded.available:
                return ((FileAttribution.LIKELY, "import_manifest", fingerprint)
                        if owner._imported_manifest else
                        (FileAttribution.VERIFIED, "run_manifest_digest", fingerprint))
            if rejected:
                return (*rejected, None)
            return FileAttribution.LIKELY, evidence or (
                "import_manifest" if owner._imported_manifest else "run_manifest_metadata_only"), fingerprint
        if recorded is None and reason != "not_regular_file":
            reason = "observed_version_changed" if expected is not None else "missing"
        attribution = (FileAttribution.NOT_THIS_RESULT
                       if recorded is not None and recorded.available and reason == "recorded_version_changed"
                       else FileAttribution.UNKNOWN)
        return attribution, reason, None

    @property
    def attribution(self):
        """Current relationship between this pathname's bytes and the result."""
        return self._assess_file()[0]

    @property
    def attribution_evidence(self):
        return self._assess_file()[1]

    def attribution_details(self):
        """Return attribution and evidence from one filesystem observation."""
        attribution, evidence, _ = self._assess_file()
        return attribution, evidence

    @property
    def attributed_to(self):
        """Other SCF output identified as the likely source of these bytes."""
        return self._file_evidence[3]

    @property
    def recorded_version(self):
        """Resolve the authoritative version without copying it from a manifest."""
        return self._version_from_manifest(result_file_manifest(self._container.result))

    def _version_from_manifest(self, manifest):
        if manifest is not None:
            return manifest_file_version(manifest, self.path(),
                                         original_input=self.name.casefold() == "input",
                                         include_cache=self.name.casefold() == "sfn")

    @property
    def observed_version(self):
        """Provisional parser observation, consumed by manifest capture."""
        return self._file_evidence[2]

    def set_attribution(
        self, attribution, *, evidence=None,
        observed_version=None, attributed_to=None,
    ):
        if not isinstance(attribution, FileAttribution):
            raise TypeError("attribution must be a FileAttribution")
        self._file_evidence = (attribution, evidence, observed_version, attributed_to)
        return self

    def clear_attribution(self):
        return self.set_attribution(FileAttribution.UNKNOWN)

    def exists(self):
        """Whether the registered pathname exists, regardless of attribution."""
        return os.path.exists(self.path())

    def is_current(self):
        """Can this file's *current bytes* be used by its owning result?"""
        return self._assess_file()[2] is not None

    def _require_current_fingerprint(self, *, required=True):
        fingerprint = self._assess_file()[2]
        if required and fingerprint is None:
            raise OSError(
                f"Result file is missing, overwritten, or not attributed: {self.path()}"
            )
        return fingerprint

    def require_current(self):
        """Validate this file once, raising for missing or wrong bytes."""
        self._require_current_fingerprint()
        return self.path()

    def path(self):
        return os.fspath(self())

    @property
    def file_type(self):
        extension = os.path.splitext(self())[1].lstrip(".").lower()
        # Grace project format is authoritative even for a named output option
        # with an older task-specific file type hint.
        if extension == "agr":
            return "agr"
        if self._definition.file_type:
            return self._definition.file_type
        return extension if extension in ResultFile.definitions else None

    @file_type.setter
    def file_type(self, value):
        self._definition.file_type = value

    def definition(self):
        return ResultFile.definitions[self.file_type]

    def value_label(self):
        # The user-facing value is the actual filename, not a format placeholder.
        return os.path.basename(self.path())

    def actions(self):
        return self.actions_with_reason()[0]

    def actions_with_reason(self):
        path = self.path()
        directory_action = ["open_directory"] if os.path.isdir(os.path.dirname(os.path.abspath(path))) else []
        attribution, reason, usable = self._assess_file()
        if not usable and not os.path.isfile(path):
            return tuple(directory_action), reason
        out = (["open", *directory_action, "copy_to"] if usable
               else ["open_unverified", *directory_action])
        plot_action = "plot" if usable else "plot_unverified"
        if self.file_type == "agr":
            out.append(plot_action)
        elif self.file_type:
            result_class = self.definition().result_class
            if result_class.can_be_plotted():
                out.append(plot_action)
            if usable and result_class.additional_actions:
                owner = self._container.result
                try:
                    task = owner.task_name if owner is not None else None
                except ValueError:
                    task = None
                out.extend(result_class.additional_actions_for_task(task))
        if usable:
            owner = self._container.result
            reason = ("imported_provenance" if owner is not None and owner.run_record is None
                      and self.name.casefold() != "output" and attribution is not FileAttribution.VERIFIED
                      and owner._imported_manifest else None)
        return tuple(out), reason

    def open_unverified(self):
        """Inspect the current pathname without attributing it to this result."""
        path = self.path()
        if not os.path.isfile(path):
            raise FileNotFoundError(path)
        _open_system_path(path)

    def plot_unverified(self, *args, **kwargs):
        """Plot current data independently, never with the old result's potential."""
        return read_plottable_file(self.path(), try_only=self.file_type).plot(*args, **kwargs)

    def __getattr__(self, name):
        if not name.startswith("_") and self.file_type:
            result_class = self.definition().result_class
            if name in result_class.additional_actions:
                return functools.partial(self._run_file_action, name)
        raise AttributeError(f"{type(self).__name__!s} has no attribute {name!r}")

    def _run_file_action(self, action, *args, **kwargs):
        return getattr(self.parsed_file(), action)(*args, **kwargs)

    @contextmanager
    def _verified_path(self, *, required=True):
        path = self.path()
        fingerprint = self._require_current_fingerprint(required=required)
        yield path if fingerprint is not None else None
        if fingerprint is not None and not FileVersion(fingerprint).is_current(path):
            raise OSError(f"Result file changed during parsing: {path}")

    def parsed_file(self, potential=None):
        """Parse the file, using its task result as context when available."""
        with self._verified_path() as path:
            return read_plottable_file(
                path, try_only=self.file_type, potential=potential,
                potential_source=self._container.result if potential is None else None,
            )

    def read_text(self, read=None):
        """Read text or parse it incrementally under the same identity check."""
        with self._verified_path() as path, open(path, encoding="utf-8", errors="replace") as stream:
            return stream.read() if read is None else read(stream)

    def export_nexus(self, destination, **kwargs):
        """Export an ARPES spectrum to a caller-selected NeXus file.

        The parsed result owns the scientific writer; callers (including GUIs)
        choose the destination and handle presentation of errors.
        """
        spectrum = self.parsed_file()
        exporter = getattr(spectrum, "to_nexus", None)
        if not callable(exporter):
            raise ValueError(f"NeXus export is unavailable for {self.path()}")
        owner = self._container.result
        if owner is not None:
            # An associated TaskResult is authoritative: never rediscover a
            # possibly unrelated neighboring .inp from the SPC filename.
            kwargs.setdefault("discover_input", False)
            if "input_parameters" not in kwargs and "input_file" not in kwargs:
                known_parameters = owner.known_input_parameters
                if known_parameters is not None:
                    kwargs["input_parameters"] = known_parameters
                elif "input" in owner.files:
                    from ..input_parameters.input_parameters_definitions import _read_input_text, _snapshot_stream

                    with owner.files["input"]._verified_path(required=False) as source:
                        if source is not None:
                            kwargs["input_file"] = _snapshot_stream(_read_input_text(source), source)
        return exporter(destination, **kwargs)

    def plot(self, *args, **kwargs):
        """Plot scientific data, forwarding options to the native plotter."""
        return self.parsed_file().plot(*args, **kwargs)

    def copy_to(self, destination):
        """Publish a verified copy atomically; preserve its filesystem metadata."""
        from kkrunner.files.staging import atomic_writer

        source = self.path()
        if os.path.isdir(destination):
            destination = os.path.join(destination, os.path.basename(source))
        with atomic_writer(os.path.realpath(destination)) as target, self._verified_path() as source:
            if os.path.exists(destination) and os.path.samefile(source, destination):
                raise shutil.SameFileError(f"{source!r} and {destination!r} are the same file")
            with open(source, "rb") as stream:
                shutil.copyfileobj(stream, target)
            target.flush()
            shutil.copystat(source, target.name)
        return destination

    def open(self):
        """Open this verified result file in its default external application."""
        _open_system_path(self.require_current())

    def open_directory(self):
        """Open the containing folder, even if the historical file has changed."""
        directory = os.path.dirname(self.path())
        if not os.path.isdir(directory):
            raise FileNotFoundError(directory)
        _open_system_path(directory)


class ResultFileDefinition(ValueDefinition):
    result_class = OutputFileOption
    name_in_grammar = False

    def __init__(self, name, file_type=None):
        self.file_type = file_type
        super().__init__(name, str, is_optional=True)

    def convert_value(self, option: Option, value: Any, item: bool = False) -> FilePath:
        """Resolve ``value`` relative to the result owning ``option``.

        ``item`` is accepted for the common value-definition conversion API.
        """
        owner = option._container.result
        directory = owner.directory if owner is not None else None
        return FilePath(value, directory)

    def validate_converted(
        self, option: Option, value: Any, why: str = "set", item: bool = False
    ) -> Tuple[ValidationResult, ...]:
        """Accept converted ``value``; remaining arguments match the common API."""
        return ()


class OutputFilesSection(Section):
    def add_file(self, name, filename, file_type=None):
        if name in self:
            option = self[name]
            option.set(filename)
            if file_type is not None:
                option.file_type = file_type
            return option
        definition = ResultFileDefinition(name, file_type)
        definition.added_to_container(self._definition)
        self._definition._members[name] = definition
        option = definition.create_object(self)
        option.set(filename)
        self._add(option)
        return option


def create_files_section(result=None):
    definition = SectionDefinition("FILES", [], result_class=OutputFilesSection)
    out = definition.create_object()
    object.__setattr__(out, "result", result)
    return out


def generated_output(
    name,
    getter,
    *,
    result_class=OutputOption,
    plot=None,
    info=None,
    display_name=None,
):
    definition = GeneratedValueDefinition(
        name,
        getter,
        result_class=result_class,
        plot=plot,
        info=info,
    )
    definition.display_name = display_name or name
    return definition


def create_output_section(name, members):
    return SectionDefinition(name, members).create_object()
