"""Shared native spherical and FULLPOT radial sections."""

import re
from ...potential_definitions import PotSectionDefinition, PotValueDefinition as V
from ...potential_sections import AtomicTypePotentialSection, PotentialSection
from ....common.configuration_definitions import SeparatorDefinition, BaseDefinition
from ....common.grammar import line_end
from ....common.grammar_types import Integer, NumpyArray


class FullpotSection(PotentialSection):
    def _validate(self, why):
        if self.has_any_value():
            super()._validate(why)


class RadialBlockDefinition(PotSectionDefinition):
    custom_class = None
    write_last_delimiter = False


def radial_array(end):
    return NumpyArray(dtype=float, trivial_parsing=True, shape=(2, -1),
                      items_per_line=5, separate_rows=True,
                      ends_with=re.compile(end), item_format="%22.14E", written_delimiter="")


class RadialSections(AtomicTypePotentialSection):
    """Native FULLPOT harmonics use shared type-level NLMFPT and active LM indices."""

    @property
    def _charge(self):
        return self.property_name == "charge"

    def _depends_on(self):
        return ["TYPES", "OCCUPATION"]

    def read_data(self, typ, block):
        super().read_data(typ, block)
        fp = block.FULLPOT
        radial = getattr(typ, self.property_name)
        if fp.NFP() is not None:
            limit = fp.NLMFPT()
            coefficients = {row.LM(): row.DATA() for row in fp.COEFFICIENTS.values()}
            if len(coefficients) != len(fp.COEFFICIENTS) or len(coefficients) + (not self._charge) != fp.NFP():
                raise ValueError("Invalid FULLPOT NFP/LM records")
            if typ.nlmfpt is not None and typ.nlmfpt != limit:
                raise ValueError("POTENTIAL and CHARGE disagree on NLMFPT")
            typ.nlmfpt = limit
            radial.fullpot = coefficients
        self._validate_radial(typ, radial, writing=False)

    def _validate_radial(self, typ, radial, *, writing):
        mesh = typ.mesh
        fullpot = self._container.SCF_INFO.FULLPOT()
        if fullpot and mesh.fullpot is None:
            raise ValueError("FULLPOT radial data require FULLPOT mesh information")
        # Preserve native record lengths: different SPR-KKR versions and
        # CLUPOTWR can use JRWS or IRTOP, including empty JRWS=0 records.
        if radial.raw_value.ndim != 2 or radial.raw_value.shape[0] != 2:
            raise ValueError(f"Invalid {self.property_name} radial array shape")
        coefficients = radial.fullpot
        if not fullpot:
            if coefficients is not None:
                raise ValueError("FULLPOT radial data with FULLPOT disabled")
            return
        if coefficients is None:
            # The native reader also accepts old charge files without RHO2NS.
            if self._charge and not writing:
                return
            raise ValueError("Missing FULLPOT radial data")
        offset = 0 if self._charge else 1
        if (typ.nlmfpt is None or any(not 1 + offset <= lm <= typ.nlmfpt
                                     or data.ndim != 2 or data.shape[0] != 2
                                     for lm, data in coefficients.items())
                or (self._charge and 1 not in coefficients)):
            raise ValueError("Invalid FULLPOT harmonic data")
        if (typ.potential is not None and typ.charge is not None
                and typ.potential.fullpot is not None and typ.charge.fullpot is not None
                and typ.charge.fullpot.keys() != typ.potential.fullpot.keys() | {1}):
            raise ValueError("POTENTIAL and CHARGE disagree on active FULLPOT harmonics")

    def write_data(self, typ, block, number):
        radial = getattr(typ, self.property_name)
        self._validate_radial(typ, radial, writing=True)
        block.TYPE = number
        block.DATA = radial.raw_value
        if radial.fullpot is not None:
            fp = block.FULLPOT
            fp.NFP = len(radial.fullpot) + (not self._charge)
            fp.NLMFPT = typ.nlmfpt
            for lm, data in sorted(radial.fullpot.items()):
                row = fp.COEFFICIENTS.add()
                row.LM = lm
                row.DATA = data


class PotentialsSection(RadialSections):
    property_name = "potential"
    property_label = "radial potential"


class PotentialSectionDefinition(RadialBlockDefinition):
    repeated_class = PotentialsSection
    write_last_delimiter = True

    def __init__(self, name="POTENTIAL", *, cluster=False, **kwargs):
        self.cluster = cluster
        charge = name == "CHARGE"
        fp = RadialBlockDefinition(
            "FULLPOT",
            [
                *([SeparatorDefinition("-", length=79)] if charge else []),
                V("NFP", Integer(min=1)),
                V("NLMFPT", Integer(min=1)),
                RadialBlockDefinition(
                    "COEFFICIENTS",
                    [V("LM", Integer(min=1)),
                     V("DATA", radial_array(r"\n?(?:LM[ \t]+|={79})"), name_in_grammar=False)],
                    name_in_grammar=False, is_optional=True,
                    is_repeated=BaseDefinition.Repeated.LIST_SECTION,
                    repeated_delimiter=line_end,
                ),
            ],
            name_in_grammar=False, is_optional=True, result_class=FullpotSection,
        )
        super().__init__(name, [
            V("TYPE", Integer(min=1)),
            V("DATA", radial_array(r"\n?(?:={79}|-{79}|NFP[ \t]+)"), name_in_grammar=False),
            fp,
            SeparatorDefinition("=", length=79),
        ], has_hidden_members=True, is_optional=True,
            is_repeated=BaseDefinition.Repeated.LIST_SECTION, **kwargs)


section = PotentialSectionDefinition
