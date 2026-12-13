"""In this module, the :class:`GrammarTypes<ase2sprkkr.common.grammar_types.GrammarType>`,
that are specific for SPR-KKR, are present."""

from ..common.grammar_types import Keyword, ObjectNumber
from .sites import Site as _Site
from .atomic_types import AtomicType as _AtomicType


class Site(ObjectNumber):
    type = _Site

    def set_from_atoms(self, option, atoms, io_data):
        if atoms is not None:
            option.clear_result()
        value = option()
        if isinstance(value, _Site):
            if atoms is None:
                raise ValueError("Resolving a site reference requires atoms")
            option.result = io_data.site_number(value)


Site.I = Site()


class AtomicType(ObjectNumber):
    type = _AtomicType

    def set_from_atoms(self, option, atoms, io_data):
        if atoms is not None:
            option.clear_result()
        value = option()
        if isinstance(value, _AtomicType):
            if atoms is None:
                raise ValueError("Resolving an atomic type reference requires atoms")
            option.result = io_data.types.value_to_class_id[value]


AtomicType.I = AtomicType()


def CoreShell(max_n, *, max_l=3, physical=True):
    """Core-shell label (e.g. 2P), with task-specific n and l limits.

    physical=False preserves legacy readers that check l < n only when
    a core state is actually used.
    """
    return Keyword(*(f"{n}{shell}" for n in range(1, max_n + 1)
                     for l, shell in enumerate("SPDF"[:max_l + 1])
                     if not physical or l < n))


def MagneticQuantumNumber():
    """Native m_j label with an odd numerator from -61 to 61 and denominator 2."""
    return Keyword(*(f"{sign}{n}/2" for sign in ("", "+", "-")
                     for n in range(1, 62, 2)))
