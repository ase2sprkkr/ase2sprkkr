from .potential import PotentialSectionDefinition, RadialSections


class ChargesSection(RadialSections):
    property_name = "charge"
    property_label = "radial charge"


class ChargeSectionDefinition(PotentialSectionDefinition):
    repeated_class = ChargesSection

    def __init__(self, name="CHARGE", **kwargs):
        super().__init__(name, **kwargs)


section = ChargeSectionDefinition
