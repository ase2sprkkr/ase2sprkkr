"""Serial core-level photoemission (KKRSPEC)."""
from ...common.grammar_types import Integer, Keyword
from ...sprkkr.sprkkr_grammar_types import CoreShell
from ...common.warnings import DataValidityError, only_complete
from ..input_parameters_definitions import InputParametersDefinition
from ..input_parameters_definitions import InputValueDefinition as V, InputSectionDefinition as Section
from .shared.spec import MODERN_INPUT, SPEC_ENERGY, SPEC_PH, SPEC_EL, spec_sections, spec_task_definition


task = spec_task_definition(
    "CLPES", output_reader="ARPES",
    extra_output_files=("{DATASET_ADSI}_corewf",),
)


@only_complete
def _validate_core_state(option):
    if not MODERN_INPUT(option):
        return
    ne = option._root.ENERGY.NE(allow_dangerous=False)
    shell = option._parent.CL(allow_dangerous=False)
    index = option(allow_dangerous=False)
    if ne is not None and len(ne) and ne[0] == 1 and shell is not None and index is not None:
        if index > 4 * "SPDF".index(shell[1]) + 2:
            return DataValidityError("IE_ICST exceeds the selected core shell state count.",
                                     paths=(("SPEC_CL", "CL"), ("SPEC_CL", "IE_ICST")))


def definition():
    info = "Initialization only; the spectrum covers the core energies extended by 3 eV on each side."
    energy = SPEC_ENERGY()
    for name in ("EMIN", "EMAX", "EMINEV", "EMAXEV"):
        energy[name].set_info(info)
    photon = SPEC_PH(ephot=1000.0)
    photon.copy_member(
        "NPOL",
        type=Keyword({key: photon["NPOL"].type.choices[key] for key in (1, 2)}),
    )
    sections = spec_sections(
        "CLPES",
        energy=energy,
        photon=photon,
        electron=SPEC_EL(momentum=False),
    )
    sections["SPEC_CL"] = Section("SPEC_CL", [
        V("IT", Integer(min=1), 1, info="Atomic type; sites with the same atomic number are also included."),
        V("CL", CoreShell(max_n=7), "2P", is_always_added=True),
        V("IE_ICST", Integer(min=1), 1, validators=_validate_core_state, info="Core state index, used only for NE=1."),
    ])
    return InputParametersDefinition(
        "clpes", sections,
        info="Core-level photoemission and photoelectron diffraction",
        description="Requires an ordered system (no CPA). Energy window is generated from core levels +/-3 eV; NE=1 selects IE_ICST. Photon energy must exceed the emission threshold.",
    )
