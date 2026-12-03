"""Definitions of radial meshes used by SPR-KKR."""

import copy
import numpy as np
from ..common.decorators import cached_class_property


class Mesh:
    """
    A base class for SPR-KKR radial meshes.
    """

    @staticmethod
    def default():
        """SPR-KKR computes the mesh itself, if zeros are given"""
        return ExponentialMesh(1e-6, 2e-2, 0, 0.0, 721, 0.0)

    def interpolate(self, coors, value):
        """Interpolate values in the given coors to the mesh coors."""
        return self.interpolator_for_coors(coors, value)(self.coors)

    def interpolator(self, values):
        return self.interpolator_for_coors(self.coors, values)

    @cached_class_property
    def CubicSpline():
        from scipy.interpolate import CubicSpline

        return CubicSpline

    @classmethod
    def interpolator_for_coors(cls, coors, values):
        v1 = abs(values[0])
        v2 = abs(values[-1])

        if v1 == 0.0:
            r_method = False
        elif v2 == 0.0:
            r_method = True
        else:
            c1 = coors[0]
            c2 = coors[-1]
            d = v1 - v2
            dr = v1 * c1 - v2 * c2
            r_method = abs(d) > abs(dr)

        if r_method:
            spl = cls.CubicSpline(coors, values * coors, extrapolate=True)
            return lambda x: spl(x) / x

        return cls.CubicSpline(coors, values)


def _clearing_property(name):

    attr = "_" + name

    def reader(self):
        return getattr(self, attr)

    def writer(self, value):
        setattr(self, attr, value)
        self._clear()

    out = property(reader)
    out = out.setter(writer)
    return out


class FullpotMesh:
    """Data describing mesh for a full potential"""

    def __init__(self, jrns, jrcri, jrcut):
        self.jrns = jrns
        self.jrcri = jrcri
        self.jrcut = jrcut

    def to_tuple(self):
        return self.jrns, self.jrcri, len(self.jrcut), self.jrcut

    @classmethod
    def from_tuple(cls, data):
        return cls(data[0], data[1], data[3])


class ExponentialMesh(Mesh):
    """
    Radial mesh definition for an atomic site.
    """

    def __init__(self, r1, dx, jrmt, rmt, jrws, rws):
        """
        Parameters
        ----------
        r1 : float
          First mesh item

        dx : float
          Logarithmic step: r_n = r_{n-1} * exp(dx)

        jrmt: int
          Last exponential sphere point in FULLPOT.

        rmt: float
          Muffin-tin radius.

        jrws: int
          ASA mesh size. May be zero in FULLPOT.

        rws: float
          Wigner-Seitz radius.
        """
        self._r1 = r1
        self._dx = dx
        self._jrmt = jrmt
        self._rmt = rmt
        self._jrws = jrws
        self._rws = rws
        self._coors = None
        self.fullpot = None

    r1 = _clearing_property("r1")
    dx = _clearing_property("dx")
    jrmt = _clearing_property("jrmt")
    rmt = _clearing_property("rmt")
    jrws = _clearing_property("jrws")
    rws = _clearing_property("rws")

    def __len__(self):
        return self.fullpot.jrcri if self.fullpot is not None else self.jrws

    @property
    def sphere_size(self):
        return self.jrmt if self.fullpot is not None else self.jrws

    def __bool__(self):
        return True

    def __getitem__(self, i):
        return self.coors[i]

    def _clear(self):
        self._coors = None

    @property
    def sphere_coors(self):
        """Exponential part of the radial mesh (ASA: the whole mesh)."""
        if self._coors is None:
            self._coors = self.r1 * np.exp(self.dx * np.arange(self.sphere_size))
        return self._coors

    @property
    def coors(self):
        if len(self) > self.sphere_size:
            raise ValueError("FULLPOT outer panel coordinates are not stored in POTFIL")
        return self.sphere_coors

    def to_tuple(self):
        return (self.r1, self.dx, self.jrmt, self.rmt, self.jrws, self.rws)

    def copy(self):
        out = copy.copy(self)
        out._coors = copy.copy(self._coors)
        out.fullpot = copy.deepcopy(self.fullpot)
        return out

    def set_fullpot(self, data):
        self.fullpot = FullpotMesh.from_tuple(data) if data is not None else None
        self._clear()

    def fullpot_tuple(self):
        if self.fullpot:
            return self.fullpot.to_tuple()
        return None

    @property
    def signature(self):
        extra = self.fullpot_tuple()
        if extra is not None:
            extra = (*extra[:3], tuple(extra[3]))
        return (*self.to_tuple(), extra)
