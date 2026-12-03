"""Atomic could be placed at the atomic site."""

from ..common.decorators import cached_property
import copy
from .radial import RadialPotential, RadialCharge, RadialValue
from .moments import Moments
from typing import Dict
import numpy as np
from ase.data import atomic_numbers, chemical_symbols


_UNSET = object()


def normalize_core_states(values):
    """Validate and normalize ordered (L, spin energies in Ry) levels."""
    states = []
    for l, energies in values:
        energies = tuple(float(energy) for energy in energies)
        if int(l) != l or l < 0 or len(energies) not in (1, 2) or not all(np.isfinite(energies)):
            raise ValueError("Invalid core state (L, ECORE)")
        if states and len(energies) != len(states[0][1]):
            raise ValueError("Inconsistent number of core-state spin channels")
        states.append((int(l), energies))
    return tuple(states)


class AtomicType:
    """Atomic type represent a type of atom, that could be placed at the atomic site.

    It can be either a real chemical element, or vacuum pseudoelement.
    It also determine the number of electrons and valence electrons.
    """

    _radial_fields = ("_potential", "_charge", "_vector_potential", "_breit_potential")

    @classmethod
    def to_atomic_type(cls, value, for_mesh=None):
        if isinstance(value, cls):
            return value.for_mesh(for_mesh)
        return cls(value, mesh=for_mesh)

    @cached_property
    def mendeleev(self):
        """Optional detailed elemental metadata from the shared provider."""
        from ..physics.atomic_data import mendeleev_element

        return mendeleev_element(self.atomic_number)

    def __init__(
        self, symbol, atomic_number=None, n_core=None, n_valence=None, n_semicore=None, n_electrons=None, mesh=None, *, label=None
    ):
        """
        Parameters
        ----------
        symbol: str or int
          Chemical symbol, e.g. Fe, N, ....
          If int is given, attempt to guess the symbol using third party library
          is done

        atomic_number: int
          Atomic number
          If it's zero, an attempt to guess it from the chemical symbol is done.

        n_core: int
          Number of core electrons
          If it's zero, an attempt to guess it from the chemical symbol/atomic number is done.

        n_valence: int
          Number of valence electrons
          If it's zero, an attempt to guess it from the chemical symbol/atomic_number is done.

        n_semicore: int
          Number of semicore electrons
          If it's zero, an attempt to guess it from the chemical symbol/atomic_number is done.

        n_electrons: int
        """
        if isinstance(symbol, (int, np.int64)):
            if atomic_number is not None and atomic_number != symbol:
                raise ValueError(f"Number of electrons in symbol ({symbol}) and atomic_number ({atomic_number}) differ")
            atomic_number = int(symbol)
            symbol = None
        else:
            symbol = symbol
            atomic_number = None if atomic_number is None else int(atomic_number)

        if atomic_number is None and symbol is None:
            raise ValueError("Unknown atomic type")

        if symbol and "_" in symbol:
            label = symbol if label is None else label
            symbol = symbol.split("_", 1)[0]
        self.label = label

        if symbol == "Vc" or atomic_number == 0 or (symbol == "X" and atomic_number is None):
            self._symbol = "Vc"
            self._atomic_number = 0
        else:
            if symbol is None:
                if atomic_number < 1 or atomic_number >= len(chemical_symbols):
                    raise ValueError(f"Unknown atomic number: {atomic_number}")
                self._atomic_number = atomic_number
                self._symbol = chemical_symbols[atomic_number]
            else:
                self._symbol = symbol
                try:
                    self._atomic_number = atomic_number if atomic_number is not None else atomic_numbers[symbol]
                except KeyError as exc:
                    raise ValueError(f"Unknown chemical element: {symbol!r}") from exc

        self._n_electrons = n_electrons
        self._n_valence = n_valence
        self._n_core = n_core
        self._n_semicore = n_semicore

        self._mesh = mesh
        self.reset()
        self.magnetisation = np.zeros(3)

        self._check_n_electrons()

    @property
    def mesh(self):
        return self._mesh

    @mesh.setter
    def mesh(self, mesh):
        if self._mesh is mesh:
            return
        # Compute all interpolations before mutating any radial container.
        values = [(value, value._values_for_mesh(mesh))
                  for name in self._radial_fields
                  if (value := getattr(self, name)) is not None]
        for radial, data in values:
            radial._assign_mesh(mesh, data)
        self._mesh = mesh

    def _check_n_electrons(
        self,
        *,
        n_core=_UNSET,
        n_valence=_UNSET,
        n_semicore=_UNSET,
        n_electrons=_UNSET,
    ):
        n_core = self._n_core if n_core is _UNSET else n_core
        n_valence = self._n_valence if n_valence is _UNSET else n_valence
        n_semicore = self._n_semicore if n_semicore is _UNSET else n_semicore
        n_electrons = self._n_electrons if n_electrons is _UNSET else n_electrons
        if (
            n_core is not None
            and n_valence is not None
            and n_semicore is not None
            and n_electrons is not None
            and n_core + n_valence + n_semicore != n_electrons
        ):
            raise ValueError(f"""The following atom setup is inconsistent:
n_electrons: {n_electrons},
n_core: {n_core},
n_valence: {n_valence},
n_semicore: {n_semicore}""")

    @property
    def atomic_number(self):
        return self._atomic_number

    def _clear_symbol_cache(self):
        try:
            del self.mendeleev
        except (AttributeError, KeyError):
            pass

        try:
            del self.atomic_number
        except (AttributeError, KeyError):
            pass

        try:
            del self.symbol
        except (AttributeError, KeyError):
            pass

        self.label = None
        self._n_core = None
        self._n_semicore = None
        self._n_valence = None
        self._n_electrons = None

    @atomic_number.setter
    def atomic_number(self, v):
        v = int(v)
        if v < 0 or v >= len(chemical_symbols):
            raise ValueError(f"Unknown atomic number: {v}")
        self._atomic_number = v
        self._clear_symbol_cache()
        self._symbol = chemical_symbols[v] if v else "Vc"

    @property
    def symbol(self):
        return self._symbol

    @symbol.setter
    def symbol(self, v):
        self._symbol = v
        self._atomic_number = None
        self._clear_symbol_cache()
        try:
            self._atomic_number = atomic_numbers[v] if v not in ["X", "Vc"] else 0
        except KeyError as exc:
            raise ValueError(f"Unknown chemical element: {v!r}") from exc

    @property
    def n_electrons(self):
        if self._n_electrons is not None:
            return self._n_electrons
        if self._n_valence is not None and self._n_core is not None and self._n_semicore is not None:
            return self._n_valence + self._n_core + self._n_semicore
        return self.atomic_number

    @n_electrons.setter
    def n_electrons(self, v):
        self._check_n_electrons(n_electrons=v)
        self._n_electrons = v
        if self._potential:
            self._potential.z = v

    @property
    def n_valence(self):
        if self._n_valence is not None:
            return self._n_valence
        if self._n_core is not None:
            return self.n_electrons - self._n_core
        if self.n_electrons == 0:
            return 0
        from ..physics.atomic_data import valence_electrons

        return valence_electrons(self.symbol)

    @n_valence.setter
    def n_valence(self, v):
        self._check_n_electrons(n_valence=v)
        self._n_valence = v

    @property
    def n_core(self):
        if self._n_core is not None:
            return self._n_core
        return self.n_electrons - self.n_valence - self.n_semicore

    @n_core.setter
    def n_core(self, v):
        self._check_n_electrons(n_core=v)
        self._n_core = v

    @property
    def n_semicore(self):
        if self._n_semicore is not None:
            return self._n_semicore
        if self._n_core is not None and self._n_valence is not None:
            return self.n_electrons - self._n_core - self._n_valence
        return 0

    @n_semicore.setter
    def n_semicore(self, v):
        self._check_n_electrons(n_semicore=v)
        self._n_semicore = v

    def __repr__(self):
        return f"({self.atomic_number})" if self.symbol == "X" else self.symbol

    def __str__(self):
        return self.__repr__()

    def to_tuple(self):
        return (self.label or self.symbol, self.atomic_number, self.n_core, self.n_valence, self.n_semicore)

    def is_vacuum(self):
        return self.atomic_number == 0

    @property
    def potential(self):
        """The radial potential data of the site"""
        return self._potential

    @potential.setter
    def potential(self, value):
        if value is None:
            self._potential = None
            return
        if not isinstance(value, RadialPotential):
            self._potential = RadialPotential(value, self._mesh, self.n_electrons)
        elif value.z is not None:
            self._potential = value.copy(self.mesh)
            self._potential.z = self._n_electrons
        else:
            self._potential = value
            self._potential.z = self._n_electrons

    @property
    def charge(self):
        """The radial charge data of the site"""
        return self._charge

    @charge.setter
    def charge(self, value):
        if value is None:
            self._charge = None
            return
        if not isinstance(value, RadialCharge):
            self._charge = RadialCharge(value, self.mesh)
        else:
            self._charge = value.for_mesh(self.mesh)

    def _radial_value(self, value):
        if value is None:
            return None
        return value.for_mesh(self.mesh) if isinstance(value, RadialValue) else RadialValue(value, self.mesh)

    @property
    def vector_potential(self):
        """Brooks orbital-polarization radial functions."""
        return self._vector_potential

    @vector_potential.setter
    def vector_potential(self, value):
        self._vector_potential = self._radial_value(value)

    @property
    def breit_potential(self):
        """Breit radial functions, indexed by spin, component, radius."""
        return self._breit_potential

    @breit_potential.setter
    def breit_potential(self, value):
        self._breit_potential = self._radial_value(value)

    @property
    def moments(self):
        """The moments data of the site"""
        return self._moments

    @moments.setter
    def moments(self, value):
        if not isinstance(value, Moments):
            value = Moments(*value)
        self._moments = value

    @property
    def core_states(self):
        """Ordered (L, spin energies in Ry); None is absent, () is zero levels."""
        return self._core_states

    @core_states.setter
    def core_states(self, values):
        self._core_states = None if values is None else normalize_core_states(values)

    def for_mesh(self, mesh):
        """Return copy for a given mesh"""
        if mesh is None:
            return self
        smesh = self.mesh
        if smesh is mesh:
            return self
        if smesh is None:
            self.mesh = mesh
            return self
        return self.copy(mesh)

    def copy(self, for_mesh=None, *, shallow=False):
        """Copy the type, optionally sharing radial arrays via ``shallow=True``."""
        out = copy.copy(self)
        target_mesh = self.mesh if for_mesh is None else for_mesh
        out._mesh = target_mesh
        for name in self._radial_fields:
            value = getattr(self, name)
            setattr(out, name, value.copy(target_mesh, shallow=shallow) if value is not None else None)
        out._moments = self.moments.copy() if self.moments is not None else None
        out.magnetisation = self.magnetisation.copy()
        return out

    def remesh(self, mesh, map: "Dict[AtomicType,AtomicType]"):
        """Return the copy for a given mesh, updating the informations
        in the map of the old: new objects, so the remeshed items will
        share the meshes."""
        if self in map:
            return map[self]
        out = map[self] = self.for_mesh(mesh)
        return out

    def reset(self):
        """Remove data produced by an SPR-KKR calculation."""
        for name in self._radial_fields:
            setattr(self, name, None)
        self._moments = None
        self.lopt = None
        self.nlmfpt = None
        self.core_states = None

    def has_electronic_data(self):
        return any(getattr(self, name) is not None for name in
                   (*self._radial_fields, "_moments", "core_states", "lopt", "nlmfpt"))

    def has_converged_data(self, fullpot=None):
        if fullpot is None:
            fullpot = self.mesh is not None and self.mesh.fullpot is not None
        return (self.potential is not None and self.charge is not None and self.moments is not None
                and (not fullpot or (self.nlmfpt is not None and self.mesh.fullpot is not None
                                    and self.potential.fullpot is not None and self.charge.fullpot is not None)))
