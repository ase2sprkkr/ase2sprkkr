"""Containers for configuration parameters of SPR-KKR tasks."""

from __future__ import annotations

import io
import os
from collections.abc import Mapping

import pyparsing as pp
from . import definitions, tasks
from .task_definition import InputParametersRegistry, TaskRegistry, TaskFile
from ..sprkkr.configuration import (
    ConfigurationFile,
    ConfigurationSection,
    ConfigurationValue,
)
from ..common.configuration_containers import BaseConfigurationContainer
from ..common.repeated_configuration_containers import RepeatedConfigurationContainer
from ..common.decorators import cached_class_property
from ..common.options import _OptionState
from ..common.warnings import DataValidityError
from ..potentials.potentials import Potential
from ..sprkkr.embedding import EMBEDDING_HOST, host_atoms

class NativeInputError(ValueError):
    """External native input cannot be interpreted as a known input format."""


class TaskSchemaError(RuntimeError):
    """The input parameters have no matching runtime task/schema association."""


# Errors that make optional external input unavailable, not arbitrary
# ValueError or RuntimeError from definition implementations.
NATIVE_INPUT_ERRORS = (OSError, UnicodeError, NativeInputError, pp.ParseBaseException, DataValidityError)


class _LazyInputParametersDefinitions(Mapping):
    """Read-only compatibility mapping that materializes only requested schemas.

    User-installed definitions can be malformed or require optional packages.
    Merely requesting a different definition must not import those modules.
    """

    def __init__(self, registry):
        self._registry = registry

    def __getitem__(self, name):
        return self._registry[name]

    def __iter__(self):
        return iter(self._registry.names())

    def __len__(self):
        return len(self._registry.names())

    def __contains__(self, name):
        return name in self._registry


class InputSection(ConfigurationSection):
    """Input parameters sections have nothing special yet."""


class InputValue(ConfigurationValue):
    """Input-file option supporting a default specific to one parameter instance."""

    _default_override = _OptionState.MISSING

    @property
    def default_value(self):
        """Return an instance-specific override of the definition default."""
        if self._default_override is not _OptionState.MISSING:
            return self._default_override
        return super().default_value

    def set_default(self, value):
        """Override this instance's definition default without setting a value."""
        if self._definition.is_generated:
            raise TypeError("Generated options cannot have instance defaults")
        if self._definition.default_value is None:
            raise ValueError(
                "An instance default can only override an existing definition default"
            )
        self._default_override = None if value is None else self._pack_value(value)

    def clear_default(self):
        """Restore the default supplied by the input-parameter definition."""
        self._default_override = _OptionState.MISSING


class InputParameters(ConfigurationFile):
    """Concrete values of an SPR-KKR input file."""

    input_parameters_registry = InputParametersRegistry(definitions)
    task_registry = TaskRegistry(input_parameters_registry, tasks)

    def __init__(self, definition, *, requested_task_name=None):
        super().__init__(definition)
        self._requested_task_name = (
            None
            if requested_task_name is None
            else str(requested_task_name).upper()
        )
        self._directory = None
        self._potential = None

    @property
    def directory(self):
        return self._directory

    @directory.setter
    def directory(self, value):
        self._directory = value

    @property
    def task_name(self):
        """Return the ASE2SPRKKR task represented by the current values."""
        name = self._definition.task_definition_name(self)
        if name is None:
            return None
        return str(name).strip().upper()

    @property
    def task_definition(self):
        """Return the task represented by the current values, if any."""
        name = self.task_name
        return None if name is None else self.task_registry[name]

    def task_definition_required(self):
        """Return the task represented by the current values, failing if detached."""
        task = self.task_definition
        if task is None:
            raise TaskSchemaError(
                "These input parameters are not associated with an SPR-KKR task definition"
            )
        expected = self.input_parameters_registry.definition_for_task(task)
        if (expected is not self._definition
                and expected.name.upper() != self._definition.derived_from_name.upper()):
            raise TaskSchemaError(
                f"Task {task.name} uses a different input schema; "
                "use change_task() to switch schemas explicitly."
            )
        return task

    @property
    def requested_task_name(self):
        """Task requested when these parameters were created or last retargeted.

        Shared input schemas may use this only as context for callable defaults.
        Concrete parameter values remain authoritative for :attr:`task_name`.
        """
        return self._requested_task_name

    @property
    def definition_name(self):
        """Return the normalized registered input-parameter schema name."""
        return self.input_parameters_registry.normalize_name(self._definition.name)

    @property
    def potential(self):
        pot = self._potential
        potfil = self.CONTROL.POTFIL.result
        if pot:
            if potfil == pot[0]:
                return pot[1]
        out = Potential.from_file(potfil) if potfil else None
        self._potential = potfil, out
        return out

    @property
    def cluster_type(self):
        """Native cluster mode; custom schemas may omit the CONTROL option."""
        if "CONTROL" not in self or "CLUTYPE" not in self.CONTROL:
            return None
        return self.CONTROL.CLUTYPE()

    def set_from_atoms(self, atoms, io_data=None):
        """Derive native input settings from periodic atoms or an embedding host."""
        host = atoms.info.get(EMBEDDING_HOST) if atoms is not None else None
        if host is not None:
            if io_data is not None:
                raise ValueError("Embedded atoms require IO data derived from their host")
            if self.CONTROL.CLUTYPE() not in (None, "embedded"):
                raise ValueError("Embedded atoms require CONTROL.CLUTYPE=embedded")
            self.CONTROL.CLUTYPE = "embedded"
            atoms = host_atoms(host)
        elif atoms is not None and self.cluster_type == "embedded":
            raise ValueError("CONTROL.CLUTYPE=embedded requires embedded atoms")
        return super().set_from_atoms(atoms, io_data)

    @staticmethod
    def _has_instance_defaults(source):
        if isinstance(source, InputValue):
            return source._default_override is not _OptionState.MISSING
        if isinstance(source, RepeatedConfigurationContainer):
            return any(
                InputParameters._has_instance_defaults(member)
                for member in source._raw_values()
            )
        if isinstance(source, BaseConfigurationContainer):
            return any(
                InputParameters._has_instance_defaults(member)
                for member in source._members.values()
            )
        return False

    @staticmethod
    def _copy_instance_defaults(source, target, copy_values):
        if isinstance(source, RepeatedConfigurationContainer):
            for key, source_member in source._raw_items():
                if key not in target:
                    if not InputParameters._has_instance_defaults(source_member):
                        continue
                    if isinstance(target._values, list):
                        while len(target._values) <= key:
                            target._add()
                    else:
                        target._add(key)
                InputParameters._copy_instance_defaults(
                    source_member, target[key], copy_values
                )
            return

        if isinstance(source, BaseConfigurationContainer):
            for name, source_member in source._members.items():
                target_member = target._members.get(name)
                if target_member is None:
                    continue
                InputParameters._copy_instance_defaults(
                    source_member, target_member, copy_values
                )
            return

        if not isinstance(source, InputValue):
            return
        if source._default_override is _OptionState.MISSING:
            return
        value = source._default_override
        if copy_values and value is not None:
            value = source._definition.copy_value(value, all_values=True)
        target._default_override = value

    def copy(self, copy_values: bool = False):
        """Copy parameters, including instance-specific defaults."""
        values = self.as_dict(copy=copy_values, only_changed="explicit")
        out = self.__class__(
            definition=self._definition,
            requested_task_name=self.requested_task_name,
        )
        out.set(values, unknown="add", retain_invalid="all", report_invalid="ignore")
        self._copy_instance_defaults(self, out, copy_values)
        return out

    def save_preset(self, name, *, overwrite=False, store=None):
        """Save explicitly assigned values as a YAML preset."""
        from .presets import PresetStore
        return (store if store is not None else PresetStore()).save(self, name, overwrite=overwrite)

    def load_preset(
        self, name, clear_first: bool = True,
        load_structural_info: bool = False, *,
        required_task=None, store=None,
    ):
        """Apply a preset; replace settings by default but keep structural paths.

        With ``clear_first=False``, only values present in the preset are
        merged. Structural/dataset fields are preserved unless explicitly
        requested using ``load_structural_info=True``.
        """
        from .presets import PresetStore
        return (store if store is not None else PresetStore()).load_into(
            self, name, clear_first=clear_first,
            load_structural_info=load_structural_info,
            required_task=required_task,
        )

    def uses_separate_single_site_contour(self):
        switches = (
            ("ENERGY", "SPLITSS"),
            ("CONTROL", "SPLITSS"),
            ("CONTROL", "FSOHFF"),
        )
        for section, name in switches:
            try:
                if self[section][name]():
                    return True
            except (KeyError, AttributeError):
                pass
        task = self.task_definition
        return task is not None and task.name == "COMPTON"

    def file_declarations(self, directory, *kinds):
        """Resolve the requested file roles under one validated task identity."""
        task = self.task_definition_required()
        files = {
            kind: self.input_parameters_registry.files_for_task(task, self, directory, kind)
            for kind in kinds
        }
        if "input" in files and self.cluster_type == "embedded":
            cluster_file = self.CONTROL.POTFIL_CLU()
            if not cluster_file:
                raise ValueError(
                    "Embedded calculation requires CONTROL.POTFIL_CLU"
                )
            cluster_path = (
                cluster_file if os.path.isabs(cluster_file)
                else os.path.join(directory, cluster_file)
            )
            files["input"] = (*files["input"], TaskFile(cluster_path))
        return files

    def input_files(self, directory):
        return self.file_declarations(directory, "input")["input"]

    def output_files(self, directory):
        return self.file_declarations(directory, "output")["output"]

    def result_files(self, directory):
        """Output files that should appear as user-facing scientific results."""
        return self.file_declarations(directory, "result")["result"]

    def cache_files(self, directory):
        return self.file_declarations(directory, "cache")["cache"]

    def output_reader(self, calculator=None, print_info=False, directory=None):
        """Create the reader for the effective task represented by these values."""
        return self.task_definition_required().output_reader(
            input_parameters=self,
            calculator=calculator,
            print_info=print_info,
            directory=directory,
        )

    def read_output_from_file(self, filename, directory=None):
        """Read a completed output through the effective task's registered reader."""
        return self.task_definition_required().read_output_from_file(
            filename,
            input_parameters=self,
            directory=directory,
        )

    def __str__(self):
        return f"<Configuration container {self._get_path()}>"

    def set_option(self, name, value):
        try:
            option = self.get_member(name, is_option=True)
        except KeyError:
            raise KeyError(f"No option with name {name} in any of the members") from None
        option.set(value)

    @classmethod
    def definition(cls, name):
        normalized = cls.input_parameters_registry.normalize_name(name)
        if normalized in cls.input_parameters_registry:
            return cls.input_parameters_registry[normalized]
        task = cls.task_registry[normalized]
        return cls.input_parameters_registry.definition_for_task(task)

    @cached_class_property
    def definitions(cls):
        return _LazyInputParametersDefinitions(cls.input_parameters_registry)

    @classmethod
    def is_task_name(cls, name):
        """Return the normalized task name when *name* identifies a task."""
        name = cls.task_registry.normalize_name(name)
        return name if name in cls.task_registry else False

    @classmethod
    def for_definition(cls, name):
        """Create input parameters using a named input-parameter definition.

        Unlike :meth:`for_task`, this also accepts shared schemas such
        as BSF and user-defined presets.
        """
        return cls.input_parameters_registry[name].create_object()

    @classmethod
    def for_task(cls, name):
        """Create input parameters for a registered SPR-KKR task."""
        task = cls.task_registry[name]
        return cls.input_parameters_registry.create_for_task(task)

    @classmethod
    def create(cls, arg):
        """Create or obtain input parameters from a task, schema, or file.

        Strings naming both a task and a schema are resolved as tasks.
        Unknown strings are treated as filenames. Existing input parameters
        instances are returned unchanged.
        """
        if isinstance(arg, str):
            name = cls.task_registry.normalize_name(arg)
            if name in cls.task_registry:
                return cls.for_task(name)
            if name in cls.input_parameters_registry:
                return cls.for_definition(name)
            if os.path.exists(arg):
                return cls.from_file(arg)
        if isinstance(arg, io.IOBase):
            return cls.from_file(arg)
        if isinstance(arg, cls):
            return arg
        raise ValueError(f"InputParameters can not be created from {arg}")

    @classmethod
    def default_parameters(cls):
        return cls.for_task("SCF")

    @classmethod
    def from_file(cls, filename, allow_dangerous: bool = False, *,
                  allow_incomplete: bool = False, report_invalid=None):
        """Read with the IPD class-level selector autodetection."""
        from .input_parameters_definitions import InputParametersDefinition

        return InputParametersDefinition.from_file(
            filename, allow_dangerous=allow_dangerous,
            allow_incomplete=allow_incomplete, report_invalid=report_invalid,
        )

    def __repr__(self):
        definition = self._definition
        name = definition.display_name
        out = f"{definition.configuration_type_name} for {name}"
        task = self.task_name
        if task is None:
            return out + " (detached schema)"
        if task != name:
            out += f" (task: {task})"
        return out

    def change_task(self, task, retain_values=False):
        if retain_values:
            vals = self.to_dict(only_changed="explicit")

        requested = self.task_registry.normalize_name(task)
        task_definition = self.task_registry[requested]
        self._definition = self.input_parameters_registry.definition_for_task(
            task_definition
        )
        self._requested_task_name = requested
        self._init_members_from_the_definition()

        if retain_values:
            self.set(
                vals,
                unknown="ignore",
                retain_invalid="none",
                report_invalid="ignore",
            )

            # Explicit TASK.TASK may select a different canonical schema.
            # Preserve requested provenance while keeping the effective task
            # and its input definition consistent.
            effective = self.task_definition
            if effective is not None:
                canonical = self.input_parameters_registry.definition_for_task(effective)
                if canonical is not self._definition:
                    values = self.to_dict(only_changed="explicit")
                    self._definition = canonical
                    self._init_members_from_the_definition()
                    self.set(
                        values,
                        unknown="ignore",
                        retain_invalid="none",
                        report_invalid="ignore",
                    )
