"""SPR-KKR task file templates and descriptive result metadata."""

from __future__ import annotations

import os
import string
from dataclasses import dataclass, replace
from typing import Callable, Optional, Union

from .definitions.shared.filenames import dataset_adsi, xray_shell_label

_FileTemplate = Union[str, os.PathLike, Callable]


@dataclass(frozen=True)
class TaskFile:
    """One task file declaration, or its resolved path with retained metadata.

    Templates and callbacks resolve against InputParameters.
    ``type`` identifies a scientific result format; ``info`` describes
    the file's contents or purpose in this task.
    ``kind`` is a filesystem contract: a directory is never inferred from a suffix.
    ``collect=False`` retains producer-side write reservations and preflight cleanup
    but excludes the file from file collection and transfer.
    A pathname may be a template or callback returning a literal path (not a
    template), a TaskFile with a literal path, an iterable of either, or None.
    The condition is evaluated against InputParameters before resolving paths.
    Returned TaskFile objects describe literal paths and cannot introduce a
    condition or change the declaration's scientific role. Set these on the
    outer declaration; other metadata comes from the returned TaskFile.
    A false condition omits the declaration; optional means a declared file
    may be absent even after successful execution.

    Examples::

        TaskFile("{DATASET_ADSI}.dos", type="DOS")
        TaskFile("{CONTROL.SFNFIL}", condition=Value("SCF.FULLPOT"))
        TaskFile("cache", kind="directory")
        TaskFile("{DATASET_ADSI}*.{TASK.CL:xray_shell}.aes", kind="pattern")

    Templates may reference parameter paths (CONTROL.SFNFIL), DATASET, or
    DATASET_ADSI (the native DATASET plus ADSI suffix). A callback receives
    the complete InputParameters, not an individual Option. The xray_shell
    format specifier converts a core level such as 2P to the native L23 label.
    """

    pathname: _FileTemplate
    type: Optional[str] = None
    info: Optional[str] = None
    optional: bool = False
    kind: str = "file"
    collect: bool = True
    write: bool = False  # An input may be modified locally by preprocessing.
    scientific: bool = False  # Resolved output belongs to the task's scientific results.
    result_name: Optional[str] = None  # Public scientific accessor; defaults to basename.
    condition: Optional[Callable] = None

    def __post_init__(self):
        if self.scientific and not self.collect:
            raise ValueError("Scientific output must be collected")
        if self.condition is not None and not callable(self.condition):
            raise TypeError("TaskFile condition must be callable or None")
        path = self.pathname
        if not callable(path):
            path = os.fspath(path)
            if not isinstance(path, str):
                raise TypeError("TaskFile pathname must be a string")
            if not path:
                raise ValueError("TaskFile pathname must not be empty")
            object.__setattr__(self, "pathname", path)
        if self.type is not None:
            object.__setattr__(self, "type", str(self.type))
        if self.info is not None and not isinstance(self.info, str):
            raise TypeError("TaskFile info must be a string or None")
        if type(self.optional) is not bool:
            raise TypeError("TaskFile optional must be a bool")

    def __str__(self):
        return str(self.pathname)


class _MissingTaskFileValue(ValueError):
    """Optional filename template field is unset."""


class _TaskFileFormatter(string.Formatter):
    def __init__(self, parameters):
        self.parameters = parameters

    def get_field(self, field_name, args, kwargs):
        if field_name in ("DATASET", "dataset"):
            value = self.parameters.CONTROL.DATASET()
        elif field_name == "DATASET_ADSI":
            value = dataset_adsi(self.parameters)
        else:
            value = self.parameters
            for key in field_name.split("."):
                value = value[key]
            if callable(value):
                value = value()
        if value is None:
            raise _MissingTaskFileValue(field_name)
        if value == "":
            raise ValueError(f"TaskFile template field {field_name!r} must not be empty")
        return value, field_name

    def format_field(self, value, format_spec):
        if format_spec == "xray_shell":
            return xray_shell_label(value)
        return super().format_field(value, format_spec)


def resolve_file_templates(parameters, directory, templates):
    """Resolve templates to concrete TaskFile values without losing metadata."""
    formatter = _TaskFileFormatter(parameters)
    files = []
    for value in templates:
        declaration = value if isinstance(value, TaskFile) else TaskFile(value)
        if declaration.condition is not None and not declaration.condition(parameters):
            continue
        callback = callable(declaration.pathname)
        paths = declaration.pathname(parameters) if callback else declaration.pathname
        if paths is None:
            continue
        if isinstance(paths, (str, os.PathLike, TaskFile)):
            paths = (paths,)
        elif not callback or isinstance(paths, (bytes, dict)):
            raise TypeError("File callback must return a path, TaskFile, iterable of paths or None")
        for value in paths:
            if isinstance(value, TaskFile):
                if value.condition is not None or (value.scientific and not declaration.scientific):
                    raise TypeError("File callback cannot introduce a condition or scientific role")
                file, path = value, value.pathname
            else:
                file, path = declaration, value
            path = os.fspath(path)
            if not isinstance(path, str):
                raise TypeError("File callback must return string paths")
            if not path:
                raise ValueError("TaskFile pathname must not be empty")
            if not callback:
                try:
                    path = formatter.format(path)
                except _MissingTaskFileValue as exc:
                    if declaration.optional:
                        continue
                    raise ValueError(
                        f"Required TaskFile template {path!r} has unset field {exc}"
                    ) from exc
            resolved = path if os.path.isabs(path) else os.path.join(directory, path)
            files.append(replace(file, pathname=resolved, condition=None,
                                 scientific=declaration.scientific))
    return tuple(files)


def as_file_spec(value):
    """Project a resolved task declaration onto KKRunner's execution contract."""
    if not isinstance(value, TaskFile):
        return value

    from kkrunner import FileSpec

    return FileSpec(
        value.pathname, optional=value.optional, kind=value.kind,
        collect=value.collect, write=value.write,
    )
