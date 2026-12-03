import numpy as np
import copy

from ..common.decorators import cached_property


def _equivalent_meshes(left, right):
    return left is not None and right is not None and left.signature == right.signature


class RadialValue:
    def __init__(self, value, mesh, fullpot=None):
        self._value = np.asarray(value)
        self._mesh = mesh
        self.fullpot = fullpot  # native LM -> two radial components, or None

    def _coordinates(self):
        if getattr(self._mesh, "fullpot", None) is None:
            return self._mesh.coors
        length = self._value.shape[-1]
        if length > self._mesh.sphere_size:
            return self._mesh.coors  # raises for unknown outer panel coordinates
        return self._mesh.sphere_coors[:length]

    @cached_property
    def interpolator(self):
        shape = self._value.shape[:-1]
        coors = self._coordinates()
        if not shape:
            return self._mesh.interpolator_for_coors(coors, self._value)

        inters = [self._mesh.interpolator_for_coors(coors, row)
                  for row in self._value.reshape(-1, self._value.shape[-1])]

        def multiinter(x):
            return np.asarray([inter(x) for inter in inters]).reshape(shape + np.shape(x))

        return multiinter

    @property
    def mesh(self):
        return self._mesh

    @mesh.setter
    def mesh(self, mesh):
        if mesh is not self._mesh:
            self._assign_mesh(mesh, self._values_for_mesh(mesh))

    def _values_for_mesh(self, mesh):
        if mesh is self._mesh or self._mesh is None or _equivalent_meshes(self._mesh, mesh):
            return self._value
        if self.fullpot is not None or getattr(self._mesh, "fullpot", None) is not None:
            raise ValueError("FULLPOT data cannot be remeshed without native panel coordinates")
        return self.interpolate(mesh.coors)

    def _assign_mesh(self, mesh, values):
        self._mesh, self._value = mesh, values
        self.__dict__.pop("interpolator", None)

    def copy(self, mesh=None, *, shallow=False):
        """Copy the radial container; interpolate only for a different mesh."""
        mesh = self.mesh if mesh is None else mesh
        values = self._values_for_mesh(mesh)
        out = copy.copy(self)
        out._assign_mesh(mesh, values.copy() if values is self._value and not shallow else values)
        if self.fullpot is not None:
            out.fullpot = {lm: data if shallow else data.copy()
                           for lm, data in self.fullpot.items()}
        return out

    def for_mesh(self, mesh):
        if mesh is self.mesh:
            return self
        return self.copy(mesh)

    def interpolate(self, coors):
        return self.interpolator(coors)

    def __call__(self, at):
        return self.interpolate(at)

    @property
    def raw_value(self):
        return self._value



class RadialCharge(RadialValue):
    pass


class RadialPotential(RadialValue):
    @staticmethod
    def from_munchen(value, mesh, z):
        return RadialPotential(value, mesh, z)

    @staticmethod
    def from_julich(value, mesh, z):
        v = np.empty_like(value)
        out = RadialPotential(v, mesh, z)
        out.julich = value
        return out

    def __init__(self, value, mesh, z, fullpot=None):
        super().__init__(value, mesh, fullpot=fullpot)
        self.z = z

    @property
    def vt(self):
        return self._value[0]

    @vt.setter
    def vt(self, val):
        self._value[0, :] = val
        self._clear()

    @property
    def bt(self):
        return self._value[1]

    @bt.setter
    def bt(self, val):
        self._value[1, :] = val
        self._clear()

    @property
    def munchen(self):
        """Potential in Munchen format"""
        return self._value

    @munchen.setter
    def munchen(self, value):
        self._value = value
        self._clear()

    @property
    def julich(self):
        """Potential in Julich format"""
        return np.stack((self.up, self.down))

    @julich.setter
    def julich(self, value):
        value = np.asarray(value)
        self._value = np.stack(
            (
                0.5 * (value[0] + value[1]) - 2 * self.zr,
                0.5 * (value[0] - value[1]),
            )
        )
        self._clear()

    @property
    def up(self):
        return self._value[0] + self._value[1] + 2 * self.zr

    @property
    def down(self):
        return self._value[0] - self._value[1] + 2 * self.zr

    def _clear(self):
        """Clear cache on a value change"""
        if "interpolator" in self.__dict__:
            del self.__dict__["interpolator"]

    @property
    def zr(self):
        return self.z / self._coordinates()
