"""This file contains SPRKKRAtoms - an enhanced version of Atoms to be used
with SPRKKR"""

from functools import lru_cache
from ase import Atoms
import numpy as np
from typing import List, Union
from .sites import Site
from .spacegroup_info import SpacegroupInfo
from .embedding import EMBEDDING_ARRAY, EMBEDDING_HOST, embedding_data, host_atoms, repeat_shift
from contextlib import contextmanager


def system_kind_for_atoms(atoms):
    """Classify the geometry for native task selection, without modifying it."""
    if atoms is None:
        return None
    if EMBEDDING_ARRAY in atoms.arrays and atoms.info.get(EMBEDDING_HOST) is not None:
        return "embedded"
    periodicity = tuple(bool(axis) for axis in atoms.get_pbc())
    if all(periodicity):
        return "3d"
    if not any(periodicity):
        return "cluster"
    if (periodicity == (True, True, False) and isinstance(atoms, SPRKKRAtoms)
            and {"left", "central", "right"}.issubset(atoms.regions)):
        return "2d"
    return "unknown"


def _restore_promoted_ase_atoms(original_class, reconstruct, args):
    """Recreate a promoted Atoms subclass before pickle restores its state."""
    obj = reconstruct(*args)
    obj.__class__ = _promoted_ase_atoms_class(original_class)
    return obj


def _reduce_promoted_ase_atoms(self, protocol):
    """Preserve the original subclass reducer while restoring the promoted type."""
    promoted_class = type(self)
    original_class = promoted_class._sprkkr_original_class
    reduction = original_class.__reduce_ex__(self, protocol)
    if isinstance(reduction, str):
        raise TypeError(
            f"Can not pickle promoted {original_class.__name__}: "
            "the original class uses a global-name reducer"
        )

    reconstruct, args, *rest = reduction
    if reconstruct is promoted_class:
        reconstruct = original_class
    if args and args[0] is promoted_class:
        args = (original_class,) + args[1:]

    return (
        _restore_promoted_ase_atoms,
        (original_class, reconstruct, args),
        *rest,
    )


@lru_cache(maxsize=None)
def _promoted_ase_atoms_class(original_class):
    """Return the unique SPRKKR-enabled class for an ASE Atoms subclass."""
    if original_class is Atoms:
        return SPRKKRAtoms

    name = f"SPRKKR{original_class.__name__}"
    return type(
        name,
        (original_class, SPRKKRAtoms),
        {
            "__module__": __name__,
            "_sprkkr_original_class": original_class,
            "__reduce_ex__": _reduce_promoted_ase_atoms,
        },
    )


class SPRKKRAtoms(Atoms):
    """ASE Atoms object extended by the data necessary for SPR-KKR calculations"""

    sites_array_name = "sprkkr_sites_data"

    @staticmethod
    def promote_ase_atoms(obj, symmetry=None, update_info=None):
        """Promote an ASE atoms object for SPR-KKR calculations.

        The object is promoted in place by replacing its ``__class__``
        with an SPRKKR-enabled subclass.

        Parameters
        ----------
        obj : ase.Atoms
            Atoms to promote.
        symmetry : bool or None, optional
            If enabled, symmetry-equivalent atoms share a site type.
            For an unpromoted object, ``None`` behaves as ``True``;
            for an existing SPRKKRAtoms object, ``None`` retains its
            present site symmetry.
        update_info : bool or None, optional
            If ``True``, recompute space-group information; if ``False``,
            never recompute it. If ``None``, update it when site
            information has already been initialized.

        Returns
        -------
        SPRKKRAtoms or None
            The promoted object, or ``None`` for a ``None`` input.
        """
        if obj is None:
            return None
        if isinstance(obj, SPRKKRAtoms):
            if symmetry is not None:
                obj.compute_sites_symmetry(symmetry)
        else:
            if symmetry is None:
                symmetry = True
            if not isinstance(obj, Atoms):
                raise ValueError(f"Can not promote class {obj} of class {obj.__class__} to {SPRKKRAtoms}")

            obj.__class__ = _promoted_ase_atoms_class(obj.__class__)

            obj._init(symmetry=symmetry)
            # if Atoms are summed with SPRKKRAtoms, the content of sites
            # can be wrong
            if update_info is not False:
                if update_info or obj.are_sites_inited():
                    obj.spacegroup_info.recompute()
        return obj

    def __init__(self, *args, potential=None, symmetry=True, **kwargs):
        """
        Creates SPRKKRAtoms atoms

        Parameters
        ----------
        *args: list
           The positionals arguments of ase.Atoms.__init__
        symmetry: bool
           The symmetry will be computed when the sites property will be initialized.
           I.e., the by-symmetry-equal atomic sites will share the same sites object.
        **kwargs: dict
           The named arguments of ase.Atoms.__init__
        """
        super().__init__(*args, **kwargs)
        self._init(symmetry, potential)

    def _init(self, symmetry=True, potential=None):
        """The initialization of the additional (not-in-ASE) properties. To be used
        by constructor and by promote_ase_atoms"""
        self._potential = potential
        self._regions = {}
        self.info["spacegroup_info"] = SpacegroupInfo(self, symmetry)

    @property
    def regions(self):
        return self._regions

    def add_region(self, region):
        """
        Add a region of a given name
        """
        self._regions[region.name] = region
        region.set_atoms(self, False)
        self.info["spacegroup_info"].recompute()

    def remove_region(self, name):
        del self._regions[name]

    def set_regions(self, regions: List):
        with self.info["spacegroup_info"].block_updating():
            self._regions = {r.name: r for r in regions}
            for region in self._regions.values():
                region.set_atoms(self)

    @property
    def symmetry(self):
        """
        Whether the sites property is/will be generated using symmetry, i.e.
        whether the Sites objects in the sites property will be shared among
        symmetric atomic sites.
        """
        return self.info["spacegroup_info"].symmetry

    @symmetry.setter
    def symmetry(self, value):
        """
        Recomputes the sites with enabled/disabled symmetry if the value of the property
        has changed.
        """
        if self.spacegroup_info.symmetry != value:
            self.compute_sites_symmetry(value)

    def update_sites_from_symbols(self):
        for number, site in zip(self.numbers, self.sites):
            site.update_atomic_number(number)

    def compute_sites_symmetry(
        self, symmetry=None, consider_old=False, symmetry_precision=1e-5, angular_precision=1e-5
    ):
        """SPRKKR has some properties shared by all by-symmetry-equal sites.
        This method can be called to recompute the equivalent sites.
        """
        self.spacegroup_info.recompute(symmetry, consider_old, symmetry_precision, angular_precision)
        self.spacegroup_info.update_spacegroup_kinds()

    def breaks_sites_symmetry(self, *args, **kwargs):
        """Cancel the use of symmetry in the structure, i.e., makes the Site object
        uniqe (not shared) for each atomic site.

        Calling this method is nearly equivalent to setting the symmetry property
        to False, however, this method always recompute the sites object, while
        setting symmetry=False recomputes the sites property only if it was previously
        set to True.
        """
        self.compute_sites_symmetry(False, *args, **kwargs)

    @property
    def sites(self):
        """The sites property holds all the information for the SPR-KKR package:
        atomic types (including number of semicore and valence electrons),
        occupancy, symmetries, meshes...
        Some of the properties are stored in the ASE atoms properties
        (e.g. occupancy, atomic symbol), however, ASE is not able to hold them
        all and/or to describe fully the SPR-KKR options; thus, these properties
        are hold in this array.

        The changes made on this array are reflected (as is possible)
        to the ASE properties, but the opposite does not hold - to reflect the changes
        in these properties please create a new Atoms object with given properties.
        """
        if SPRKKRAtoms.sites_array_name not in self.arrays:
            self.spacegroup_info.recompute(init=True)
        return self.arrays[SPRKKRAtoms.sites_array_name]

    @sites.setter
    def sites(self, v):
        """Set the sites property and updatei/clear all the other dependent
        properties (symbols, occupancy, spacegroup_info) according to the sites."""
        self.set_sites(v)

    @sites.deleter
    def sites(self):
        del self.arrays[SPRKKRAtoms.sites_array_name]

    def are_sites_inited(self):
        return SPRKKRAtoms.sites_array_name in self.arrays

    def set_sites(
        self, sites: np.ndarray, spacegroup_info: Union[SpacegroupInfo, bool, None] = None, update: bool = True
    ):
        """Set the sites property and update all other dependent
        properties (symbols, occupancy) according to the sites.

        Unlike ``sites`` setter, this method  allow also set the spacegoup_info
        containing the computed informations about the symmetry.

        Parameters
        ----------
        sites
         The array of the :class:`ase2sprkkr.sprkkr.sites.Site` objects.

        sg_info
         Information, about the symmetry.
         If None is given, no info is available, the symmetry will be determined if needed.
         If False, there is no symmetry.
         If True, retain the current symmetry.

        update
         Pass False to prevent updating spacegroup_kinds and occupancy
        """
        an = np.zeros(len(sites), dtype=int)
        for i, j in enumerate(sites):
            an[i] = j.occupation.primary_atomic_number
        self.set_atomic_numbers(an)

        if spacegroup_info is True:
            # retain the current symmetry
            pass
        elif spacegroup_info is False:
            self.info["spacegroup_info"] = SpacegroupInfo(self, symmetry=False)
        elif spacegroup_info:
            self.info["spacegroup_info"] = spacegroup_info
        self.set_array(SPRKKRAtoms.sites_array_name, sites)
        if update:
            self.spacegroup_info.update_spacegroup_kinds()

    @property
    def spacegroup_info(self):
        return self.info["spacegroup_info"]

    @contextmanager
    def _without_embedding_host_for_copy(self):
        """Avoid deep-copying a possibly enormous host Potential in ASE info.

        Temporarily substitute a separate dictionary; do not mutate the
        original info dictionary. Always restore it even if ASE raises.
        """
        old_info = self.info
        host = old_info.get(EMBEDDING_HOST)
        if EMBEDDING_HOST in old_info:
            self.info = {k: v for k, v in old_info.items() if k != EMBEDDING_HOST}
        try:
            yield host
        finally:
            self.info = old_info

    def __getitem__(self, i):
        with self._without_embedding_host_for_copy() as host:
            out = super().__getitem__(i)
        if isinstance(out, Atoms):
            if host is not None:
                out.info[EMBEDDING_HOST] = host
            if "spacegroup_info" in out.info:
                out.info["spacegroup_info"] = out.info["spacegroup_info"].copy_for(out)
                if self.are_sites_inited():
                    out.info["spacegroup_info"].recompute(copy=True)
        return out

    @property
    def embedding_host(self):
        """Embedding host; the stored value lives in Atoms.info."""
        return self.info.get(EMBEDDING_HOST)

    @embedding_host.setter
    def embedding_host(self, host):
        reference = host_atoms(host)
        if EMBEDDING_ARRAY in self.arrays:
            rows = embedding_data(self)
            if np.any(rows[:, 0] < 0) or np.any(rows[:, 0] >= len(reference)):
                raise ValueError("Some embedded sites are absent from the new host")
        self.info[EMBEDDING_HOST] = host

    @classmethod
    def from_embedding(cls, host, sites):
        """Build explicit cluster atoms from (host_site, cell_index, occupation).

        Host-site indices are zero-based, and cell_index takes 2 or 3
        integers according to the host dimensionality (or native N5VEC).
        Set occupation=None to inherit the host site's chemical occupation
        without sharing its mutable SiteType or radial data.
        """
        from .atomic_types import AtomicType
        from .embedding_geometry import HostSite
        from .occupations import Occupation

        reference = host_atoms(host)
        entries = list(sites)
        if not entries:
            raise ValueError("At least one embedded site is required")
        if any(len(row) != 3 for row in entries):
            raise ValueError("Each entry must be (host_site, cell_index, occupation)")

        # Normalize native/short cell indices before duplicate detection.
        # A missing occupation means inherit the host chemistry (not its
        # mutable SiteType or radial arrays).
        normalized = []
        seen = set()
        for index, cell_index, occupation in entries:
            if isinstance(index, bool) or not isinstance(index, (int, np.integer)) or not 0 <= index < len(reference):
                raise IndexError("Invalid zero-based host-site index")
            site = HostSite(int(index), cell_index).canonical(host)
            if site in seen:
                raise ValueError("A host site and cell translation may only occur once")
            seen.add(site)
            if occupation is None:
                if isinstance(reference, SPRKKRAtoms) and reference.are_sites_inited():
                    occupation = reference.sites[index].occupation.to_dict(True)
                else:
                    occupation = Occupation.for_atom_from_ase_atoms(reference, index).to_dict(True)
            normalized.append((site.original_site, site.cell_index, occupation))
        entries = normalized
        indices = [row[0] for row in entries]
        symbols = []
        for _, _, occ in entries:
            if isinstance(occ, str):
                symbol = occ
            elif isinstance(occ, dict) and occ:
                key = next(iter(occ))
                symbol = key.symbol if isinstance(key, AtomicType) else key
            else:
                raise TypeError("Occupation must be a symbol or nonempty occupation dictionary")
            # ASE calls the vacuum pseudo-atom X; SPR-KKR calls it Vc.
            symbols.append("X" if symbol == "Vc" else symbol)
        atoms = cls(symbols=symbols, positions=np.asarray(reference.positions)[indices].copy(),
                    cell=reference.cell.copy(), pbc=False, symmetry=False)
        atoms.arrays[EMBEDDING_ARRAY] = np.column_stack(
            (indices, np.zeros((len(entries), 5), dtype=int))
        )
        atoms.info[EMBEDDING_HOST] = host
        from ..potentials.definitions.sections.scf_info import initial_cluster_scf
        atoms.info["sprkkr_scf"] = initial_cluster_scf(reference.info.get("sprkkr_scf", {}))
        for i, (_, cell_index, occupation) in enumerate(entries):
            atoms.sites[i].embedding.cell_index = cell_index
            atoms.sites[i].occupation = occupation if isinstance(occupation, dict) else {occupation: 1.0}
        return atoms

    @property
    def potential(self):
        if self._potential is None:
            # Import on first use: importing potentials while SPRKKRAtoms is
            # being defined can recurse into an unfinished sprkkr.configuration.
            from ..potentials.potential_base import Potential

            return Potential.from_atoms(self)
        return self._potential

    def has_potential(self):
        return self._potential is not None

    def sprkkr_has_converged_data(self):
        """Return whether all atomic types contain restartable SCF data."""
        if not self.are_sites_inited():
            return False
        from .io_data import WriteIoData
        return WriteIoData(self).has_converged_data()

    @property
    def sprkkr_scf(self):
        """Authoritative SCF information, using native field names."""
        return self.info.setdefault("sprkkr_scf", {})

    def sprkkr_is_scf_converged(self):
        """Check the physical SCF status without creating a native potential."""
        return self.sprkkr_scf.get("SCFSTATUS", "START") == "CONVERGED"

    def sprkkr_reset_potential(self):
        """Reset all SPR-KKR potential data stored in the atoms."""
        self._clear_sprkkr_potential_data()
        if self._potential is not None:
            self._potential.reset(update_atoms=False)
            self._potential.set_from_atoms()

    def _clear_sprkkr_potential_data(self):
        from .radial_meshes import Mesh
        site_types = {site.site_type for site in self.sites}
        meshes = {mesh: Mesh.default() for mesh in {site.mesh for site in site_types}}
        for typ in {typ for site in site_types for typ in site.occupation.atomic_types()}:
            typ.reset()
            typ.mesh = meshes[typ.mesh]
        for site in site_types:
            site.mesh = meshes[site.mesh]
        self.sprkkr_scf["SCFSTATUS"] = "START"

    def copy(self, *, shallow=False):
        """Copy the physical structure, including its attached native potential.

        Site/type/mesh sharing is retained within the independent copy. An
        embedding host remains an external reference shared with the source.

        ``shallow=True`` shares radial NumPy arrays and attached-potential
        option values. Geometry, sites, atomic-type containers, meshes and
        regions remain independent, so geometry/occupation edits and value
        replacement do not change the source. In-place writes to shared value
        arrays affect both structures; use the default copy for those edits.
        """
        with self._without_embedding_host_for_copy() as host:
            out = super().copy()
        if host is not None:
            out.info[EMBEDDING_HOST] = host
        SPRKKRAtoms.promote_ase_atoms(out)
        if "sprkkr_scf" in self.info:
            from copy import deepcopy
            out.info["sprkkr_scf"] = deepcopy(self.sprkkr_scf)
        spacegroup_info = self.spacegroup_info.copy_for(out)
        out.info["spacegroup_info"] = spacegroup_info
        if self.are_sites_inited():
            out.set_sites(Site.copy_sites(out.sites, out, shallow=shallow), spacegroup_info=True)
        for name, region in self.regions.items():
            out._regions[name] = region.copy_for_atoms(out, add=False)
        if self._potential is not None:
            potential = self._potential.copy(copy_values=not shallow)
            potential.atoms = out
            potential._complete = self._potential._complete
            out._potential = potential
        return out

    def __imul__(self, m):
        """Repeat Sites and host translations in step with ASE geometry."""
        if isinstance(m, (int, np.integer)):
            repeat = (int(m),) * 3
        else:
            repeat = tuple(m)
        if len(repeat) != 3 or any(not isinstance(v, (int, np.integer)) or v < 0 for v in repeat):
            raise ValueError("repeat requires three non-negative integer multipliers")
        # ASE permits zero-length repetitions, which produce an empty Atoms
        # object. Do not attempt to resolve host translations in that case.
        if 0 in repeat:
            super().__imul__(repeat)
            return self
        sites_before = self.sites.copy() if self.are_sites_inited() else None
        old_cell = np.asarray(self.cell).copy()
        mapping = embedding_data(self).copy() if EMBEDDING_ARRAY in self.arrays else None
        host = self.embedding_host
        shifts = []
        if mapping is not None:
            if host is None:
                raise ValueError("Cannot repeat a cluster without sprkkr_embedding_host")
            # Resolve all translations *before* modifying this Atoms.
            for i in range(repeat[0]):
                for j in range(repeat[1]):
                    for k in range(repeat[2]):
                        shifts.append(repeat_shift(host, np.dot((i, j, k), old_cell)))
        super().__imul__(repeat)
        if sites_before is not None and len(sites_before):
            count = len(sites_before)
            new_sites = np.empty(len(self), dtype=object)
            for block in range(len(self) // count):
                for i, site in enumerate(sites_before):
                    new_sites[block * count + i] = site if block == 0 else Site(site.site_type)
            self.set_array(self.sites_array_name, new_sites)
            self.spacegroup_info._dataset = None
        if mapping is not None:
            new_mapping = np.tile(mapping, (len(shifts), 1))
            for block, shift in enumerate(shifts):
                n = len(mapping)
                new_mapping[block * n:(block + 1) * n, 1:6] += shift
            self.set_array(EMBEDDING_ARRAY, new_mapping)
        return self

    def _promote_if_other(self, other):
        if self.are_sites_inited():
            SPRKKRAtoms.promote_ase_atoms(other)
            other.sites
        elif isinstance(other, SPRKKRAtoms) and other.are_sites_inited():
            self.sites

    def __add__(self, other):
        return super().__add__(other)

    def __iadd__(self, other):
        return super().__iadd__(other)

    def extend(self, other):
        if EMBEDDING_ARRAY in self.arrays or EMBEDDING_ARRAY in other.arrays:
            if EMBEDDING_ARRAY not in self.arrays or EMBEDDING_ARRAY not in other.arrays:
                raise ValueError("Cannot extend an embedded cluster with non-embedded atoms")
            if self.embedding_host is not other.info.get(EMBEDDING_HOST):
                raise ValueError("Embedded atoms must reference the same host when extending")
        self._promote_if_other(other)
        ln = len(self)
        super().extend(other)
        if "spacegroup_kinds" in self.arrays:
            sk = self.arrays["spacegroup_kinds"]
            # There is no existing kind to shift by when extending an empty
            # promoted Atoms object (for example for a zero-repeat region).
            shift = np.max(sk[:ln]) + 1 if ln else 0
            sk[ln:] += shift
            if "occupancy" in self.info or "occupancy" in other.info:
                self.info.setdefault("occupancy", {})
                self.info["occupancy"].update(
                    {str(int(i) + shift): v for i, v in other.info.get("occupancy", {}).items()}
                )
        self.info["spacegroup_info"]._dataset = None
        if self.are_sites_inited():
            sites = self.sites
            for i in range(ln, len(self)):
                sites[i] = sites[i].copy(self)


