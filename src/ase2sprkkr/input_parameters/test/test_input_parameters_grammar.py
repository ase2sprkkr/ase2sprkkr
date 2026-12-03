import io
from functools import partial

import numpy as np
import pyparsing as pp
import pytest

from ...common import grammar_types as gt
from ...common.configuration_containers import CustomSection, Section
from ...common.options import CustomOption, Option
from ...common.warnings import DataValidityError
from .. import input_parameters
from .. import input_parameters_definitions as cd
from ._pytest_helpers import as_array, assert_equal, assert_not_valid, assert_parse

V = cd.InputValueDefinition


@pytest.mark.slow
def test_input_parameters_definition():
    definition = cd.InputParametersDefinition.definition_from_dict(
        {
            "ENERGY": [
                V("GRID", gt.SetOf(int, length=1), fixed_value=3),
                V("NE", gt.SetOf(int, min_length=1)),
                V("Ime", float, 0.0),
            ],
            "SITES": [V("NL", int)],
        }
    )
    grammar = definition.grammar()
    check_parse = partial(assert_parse, grammar=grammar)
    check_invalid = partial(assert_not_valid, grammar=grammar)

    # Real sections exercise ordinary values, fixed values, reversed order,
    # optional blank lines, custom numeric/flag members, and multiline sections.
    # Indentation changes a native section header into custom values.
    for separator in ("\n\n", "\n    # comment\n", " # comment\n"):
        energy = {"GRID": as_array(3), "NE": as_array(300)}
        check_parse(
            "ENERGY GRID={3} NE={300}" + separator + "    SITES NL=2",
            {"ENERGY": {**energy, "SITES": True, "NL": 2}},
        )
        check_parse(
            "ENERGY GRID={3} NE={300}" + separator + "SITES NL=2",
            {"ENERGY": energy, "SITES": {"NL": 2}},
        )
    for invalid in (
        "ENERGY GRID={1}", " ENERGY GRID={3}", "ENERGY Ime=0.5\n\nNE={5}",
        "ENERGY GRID={3} NE={300}\nSITES NL=2\nSITES NL=3",
    ):
        check_invalid(invalid)

    parameters = definition.read_from_file(io.StringIO(
        "ENERGY Ime=0.5\n    NE={300,200}\n\n    GRID={3} NXXX NZZZ=4\n"
        "    # comment\nSITES NL=2\n\nXSITES NR=3 FLAG\n    FLOAT=3.5"
    ))
    assert parameters.ENERGY.Ime() == 0.5
    assert_equal(parameters.ENERGY.GRID(), as_array(3))
    assert parameters.ENERGY.NXXX() is True and parameters.ENERGY.NZZZ() == 4
    assert parameters.XSITES.NR() == 3 and parameters.XSITES.FLAG() is True
    assert parameters.XSITES.FLOAT() == 3.5
    assert isinstance(parameters, input_parameters.InputParameters)
    assert isinstance(parameters["ENERGY"], Section)
    assert isinstance(parameters["ENERGY"]["NE"], Option)
    assert isinstance(parameters["ENERGY"]["NXXX"], CustomOption)
    assert isinstance(parameters.ENERGY.NXXX, CustomOption)

    parameters.ENERGY.NXXX.set(5)
    assert parameters.ENERGY.NXXX() == 5
    parameters.ENERGY.NXXX.remove()
    assert not hasattr(parameters.ENERGY, "NXXX")

    assert_equal(parameters["ENERGY"].NE(), np.array((300, 200)))
    copied = parameters.copy(copy_values=True)
    assert type(copied.XSITES) is type(parameters.XSITES)
    assert type(copied.XSITES.NR) is type(parameters.XSITES.NR)
    copied.ENERGY.NE[0] = 100
    assert_equal(parameters["ENERGY"].NE(), np.array((300, 200)))
    shared = copied.copy()
    shared.ENERGY.NE[0] = 150
    assert_equal(copied["ENERGY"].NE(), np.array((150, 200)))
    copied.ENERGY.NE[0] = 180
    assert_equal(shared["ENERGY"].NE(), np.array((180, 200)))

    assert parameters["SITES"].NL() == 2
    assert parameters.find("NL").get_path() == "SITES.NL"
    parameters.find("NL").set(3)
    assert parameters["SITES"].NL() == 3
    assert isinstance(parameters["XSITES"], CustomSection)

    output = io.StringIO()
    parameters.save_to_file(output)
    output.seek(0)
    reread = definition.read_from_file(output)
    assert str(parameters.as_dict()) == str(reread.as_dict())

    with pytest.raises(DataValidityError):
        parameters.ENERGY.NE = "sss"
    parameters.ENERGY.NE.set_dangerous("sss")
    output = io.StringIO()
    parameters.save_to_file(output)
    output.seek(0)
    with pytest.raises(pp.ParseBaseException):
        definition.read_from_file(output)
    output.seek(0)
    reread = definition.read_from_file(output, allow_dangerous=True)
    assert parameters.ENERGY.NE() == "sss"
    assert str(parameters.as_dict()) == str(reread.as_dict())


def test_explicit_nonoptional_values_in_unordered_input_sections():
    """Only explicitly non-optional items must appear in unordered input."""
    definition = cd.InputParametersDefinition("required_unordered", [
        cd.InputSectionDefinition("MAIN", [
            V("VALUE", 7, is_optional=False),
            V("DEFAULT", 9),
            V("OTHER", 11, is_optional=True),
        ], is_optional=False),
        cd.InputSectionDefinition("EXTRA", [V("FLAG", 1)]),
    ])

    assert definition["MAIN"]["VALUE"].is_optional is False
    assert definition["MAIN"]["DEFAULT"].is_optional is True
    assert definition["EXTRA"].is_optional is True
    parsed = definition.read_from_string("MAIN VALUE=7")
    assert parsed.MAIN.VALUE() == 7
    assert parsed.MAIN.DEFAULT() == 9

    with pytest.raises(pp.ParseBaseException, match=r"MAIN\.VALUE"):
        definition.read_from_string("MAIN OTHER=11")
    with pytest.raises(pp.ParseBaseException, match=r"MAIN"):
        definition.read_from_string("EXTRA FLAG=1")

    copied = definition.copy()
    with pytest.raises(pp.ParseBaseException, match=r"MAIN\.VALUE"):
        copied.read_from_string("MAIN OTHER=11")
