"""Common SPR-KKR potential API and native-grammar dispatch.

The public Potential entry point parses POTFIL and CLUPOT with a single
pyparsing alternative expression. Each concrete subclass uses only its native
grammar. No NQ/NQCLU text probe, file rewind or parser retry is involved.
"""

from contextlib import ExitStack
from functools import lru_cache
from io import StringIO
from os import PathLike

import pyparsing as pp

from kkrunner.files.fingerprints import file_fingerprint

from ..common.decorators import class_property, cache
from ..common.file_utils import filename_from_file
from ..common.grammar import GrammarPool
from ..common.warnings import DataValidityWarning, ValidationResult, catch_warnings_of
from ..common.temporary import temporary_option_value
from ..sprkkr.io_data import ReadIoData, WriteIoData
from ..sprkkr.configuration import ConfigurationFile
from ..sprkkr.sprkkr_atoms import SPRKKRAtoms


class PotentialFileChanged(RuntimeError):
    """A potential file changed while it was being parsed."""


def require_unchanged_potential(path, fingerprint):
    try:
        if file_fingerprint(path) == fingerprint:
            return
    except OSError:
        pass
    raise PotentialFileChanged(f"Potential file changed while it was being read: {path}")


class _NativeAlternative(pp.ParseElementEnhance):
    """Keep a native grammar's committed failures local to its alternative."""

    def parseImpl(self, instring, loc, do_actions=True):
        try:
            return self.expr._parse(instring, loc, do_actions)
        except pp.ParseFatalException as exc:
            raise pp.ParseException(
                exc.pstr, exc.loc, exc.msg, exc.parser_element
            ) from None


@lru_cache(maxsize=4)
def _file_grammar(allow_dangerous=False, kind=None):
    """Build the two native grammar alternatives once, without mutation.

    Grouping the alternatives names their parse results while keeping the
    original root grammar and its parse_return() representation intact.
    """
    from .definitions.potential import potential_definition
    from .definitions.cluster import cluster_definition

    definitions = {
        "periodic": potential_definition,
        "embedded": cluster_definition,
    }
    names = (kind,) if kind else ("periodic", "embedded")
    # Each lease owns the complete composed parser, including the mutable
    # state of its native alternatives. Never embed a pool as a parser.
    def build():
        alternatives = []
        for name in names:
            grammar = definitions[name].grammar(allow_dangerous=allow_dangerous).build()
            if kind is None:
                grammar = _NativeAlternative(grammar)
            alternatives.append(pp.Group(grammar)(name))
        # Or probes without parse actions, but native grammars depend on those
        # actions for delimiters and table lengths. Their headers distinguish
        # the two formats, so ordered alternatives can parse them normally.
        return (alternatives[0] if len(alternatives) == 1
                else pp.MatchFirst(alternatives))

    return GrammarPool(build)


class Potential(ConfigurationFile):
    """Base of periodic and embedded potentials, with a unified reader.

    For backward compatibility, direct Potential() construction returns a
    PeriodicPotential. Explicitly use PeriodicPotential or EmbeddedPotential
    when the native format is known.
    """

    def __new__(cls, *args, **kwargs):
        if cls is Potential:
            from .potentials import PeriodicPotential
            return super().__new__(PeriodicPotential)
        return super().__new__(cls)

    @class_property
    @cache
    def potential_definition(cls):
        """Periodic definition retained for historical Potential usage."""
        from .definitions.potential import potential_definition
        return potential_definition

    @classmethod
    def from_file(
        cls, filename, atoms=None, allow_dangerous=False, *,
        host=None, check_file_unchanged=False,
    ):
        """Read POTFIL or CLUPOT from a path, seekable fd or one-pass stream.

        A base-class call uses one alternative grammar; a concrete subclass accepts
        only its own native grammar. A host is optional for parsing CLUPOT,
        but required to reconstruct its ASE atoms. A supplied FileFingerprint
        in check_file_unchanged reuses the caller's initial observation.
        """
        from .potentials import PeriodicPotential
        from .cluster_potentials import EmbeddedPotential
        from .definitions.potential import potential_definition
        from .definitions.cluster import cluster_definition

        if cls is Potential:
            kind = None
        elif issubclass(cls, EmbeddedPotential):
            kind = "embedded"
        elif issubclass(cls, PeriodicPotential):
            kind = "periodic"
        else:
            raise TypeError(f"Unsupported Potential subclass: {cls!r}")

        if check_file_unchanged:
            if not isinstance(filename, (str, bytes, PathLike)):
                raise TypeError("check_file_unchanged requires a filesystem path")
            if check_file_unchanged is True:
                check_file_unchanged = file_fingerprint(filename)

        if hasattr(filename, "read"):
            contents = filename.read()
        else:
            with open(filename, encoding="utf-8") as fd:
                contents = fd.read()
        if isinstance(contents, bytes):
            contents = contents.decode("utf-8")

        # Both full grammars are tried within a single pyparsing expression;
        # no retry and no separate, possibly fragile format discriminator.
        with catch_warnings_of(ValidationResult) as parse_issues:
            parsed = _file_grammar(allow_dangerous, kind).parse_string(
                contents, parse_all=True
            )

        definitions = {
            "periodic": potential_definition,
            "embedded": cluster_definition,
        }
        selected = next(name for name in definitions if name in parsed)
        definition = definitions[selected]
        values = definition.parse_return(parsed[selected])
        potential = definition.result_class(definition=definition)

        potential._apply_parsed_values(values, parse_issues)

        potential._filename = filename_from_file(filename, None)
        potential._finish_read(atoms, host)
        if check_file_unchanged:
            require_unchanged_potential(filename, check_file_unchanged)
        return potential

    @classmethod
    def from_string(cls, content, atoms=None, allow_dangerous=False, *, host=None):
        return cls.from_file(
            StringIO(content), atoms, allow_dangerous, host=host
        )

    def __init__(self, atoms=None, definition=None, set_from_atoms=True):
        self._atoms = None
        self._complete = False
        super().__init__(definition if definition is not None else self.potential_definition)
        self.atoms = atoms
        if atoms is not None and set_from_atoms:
            self.set_from_atoms()

    @classmethod
    def from_atoms(cls, atoms):
        """Return the potential attached to atoms, creating it only if necessary."""
        from .potentials import PeriodicPotential
        from .cluster_potentials import EmbeddedPotential

        atoms = SPRKKRAtoms.promote_ase_atoms(atoms)
        native = PeriodicPotential if any(atoms.pbc) else EmbeddedPotential
        if cls is not Potential and not issubclass(native, cls):
            raise ValueError("Atoms do not match the requested potential format")
        if atoms.has_potential():
            potential = atoms.potential
            if not isinstance(potential, native):
                raise ValueError("Attached potential does not match the structure")
            if native is EmbeddedPotential and potential.host is not atoms.embedding_host:
                raise ValueError("Attached cluster potential references a different host")
            return potential
        potential = native(atoms=atoms)
        atoms._potential = potential
        return potential

    def make_complete(self):
        self._complete = True

    def _can_update_atoms(self):
        return True

    @property
    def atoms(self):
        if self._atoms is None and self._complete and self._can_update_atoms():
            self.update_atoms()
        return self._atoms

    @atoms.setter
    def atoms(self, atoms):
        self._atoms = atoms

    def _resolve_host(self, atoms, host):
        pass

    def _finish_read(self, atoms, host):
        self._resolve_host(atoms, host)
        self.make_complete()
        if atoms is not False:
            if self._can_update_atoms():
                result = self.update_atoms(atoms)
                self.atoms = result
                if not result.has_potential():
                    result._potential = self
            elif atoms is not None:
                raise ValueError("An embedded potential needs its host to reconstruct atoms")

    def read_from_file(self, file, atoms=None, allow_dangerous=False,
                       allow_incomplete=False, report_invalid=None, *, host=None):
        super().read_from_file(file, allow_dangerous=allow_dangerous,
                               allow_incomplete=allow_incomplete,
                               report_invalid=report_invalid)
        self._finish_read(atoms, host)

    def _read_io_data(self):
        return ReadIoData()

    def update_atoms(self, atoms=None, *, host=None):
        """Apply native sections to atoms; reuse a supplied compatible structure."""
        attach = atoms is None
        if atoms is None:
            atoms = self._atoms
        self._resolve_host(atoms, host)
        if not self._can_update_atoms():
            raise ValueError("An embedded potential needs its host to reconstruct atoms")
        atoms = SPRKKRAtoms.promote_ase_atoms(atoms)
        io_data = self._read_io_data()
        done = set()

        def apply(section):
            nonlocal atoms
            name = section._definition.name
            if name in done:
                return
            done.add(name)
            for dependency in section._depends_on():
                if dependency in self:
                    apply(self[dependency])
            updated = section._update_atoms(atoms, io_data)
            if updated is not None:
                atoms = updated

        for section in self:
            apply(section)
        if attach:
            self.atoms = atoms
            if not atoms.has_potential():
                atoms._potential = self
        self.make_complete()
        return atoms

    def _prepare_write_io(self, atoms, io_data):
        pass

    def set_from_atoms(self, atoms=None, io_data=None, *, restart_scf=False):
        """Synchronize native sections with the authoritative atomic structure."""
        if atoms is None:
            atoms = self.atoms
        atoms = SPRKKRAtoms.promote_ase_atoms(atoms)
        if atoms is None:
            raise ValueError("No atoms available to serialize")
        atoms.update_sites_from_symbols()
        if io_data is None:
            io_data = WriteIoData(atoms)
        io_data["potential.restart_scf"] = restart_scf
        io_data["potential.write_radial"] = io_data.has_converged_data()
        self._prepare_write_io(atoms, io_data)
        if not io_data["potential.write_radial"] and io_data.has_electronic_data:
            if atoms.sprkkr_scf.get("FULLPOT") and not io_data.get("potential.discard_radial"):
                raise ValueError("Incomplete FULLPOT electronic data")
            if not io_data.get("potential.discard_radial"):
                DataValidityWarning.warn("Incomplete electronic data; radial sections will not be written")
        if self._atoms is None:
            self.atoms = atoms
        out = super().set_from_atoms(atoms, io_data)
        self.make_complete()
        return out

    def _write_overrides(self, status):
        if status is not None:
            yield self.SCF_INFO.SCFSTATUS, status

    def save_to_file(self, file, atoms=None, *, validate="save",
                     restart_scf=False, scf_status=None):
        """Synchronize once, then apply output-only SCF overrides."""
        status = "START" if restart_scf else scf_status
        if atoms is not False:
            if status == "START":
                self.set_from_atoms(atoms, restart_scf=True)
            else:
                self.set_from_atoms(atoms)
        with ExitStack() as stack:
            for option, value in self._write_overrides(status):
                stack.enter_context(temporary_option_value(option, value))
            return super().save_to_file(file, False, validate=validate)

    def is_scf_converged(self, atoms=None):
        if atoms is None:
            atoms = self._atoms
        return (atoms.sprkkr_is_scf_converged() if atoms is not None
                else self.SCF_INFO.SCFSTATUS() == "CONVERGED")

    def reset(self, update_atoms=True):
        """Reset non-mandatory native sections, optionally applying them to atoms.

        Use atoms.sprkkr_reset_potential() to discard the physical electronic
        data and regenerate the native representation from the structure.
        """
        for section in list(self):
            if not section._definition.mandatory:
                section.reset()
        self.SCF_INFO.SCFSTATUS = "START"
        if update_atoms and self._can_update_atoms():
            self.update_atoms()
