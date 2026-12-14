import io
import pickle
import warnings
from functools import partial

import numpy as np
import pyparsing as pp
import pytest

from ...common.grammar import generate_grammar
from ...common.warnings import DataValidityError, DataValidityErrors, DataValidityWarning, only_complete
from ...common.configuration_transaction import ConfigurationTransaction, PostChangeHookError
from .. import input_parameters as input_parameters
from .. import input_parameters_definitions as cd
from ._pytest_helpers import assert_equal, assert_not_valid, assert_parse, parse
from ._test_callbacks import (
    root_validator_matching_values as _root_validator_matching_values,
    root_validator_reject_all as _root_validator_reject_all,
    root_validator_warning as _root_validator_warning,
    section_validator_warning as _section_validator_warning,
    validator_error_if_three as _validator_error_if_three,
    validator_warning_if_two as _validator_warning_if_two,
    warning_condition_if_two as _warning_condition_if_two,
)

V = cd.InputValueDefinition


def test_section_delimiter_value():
    with generate_grammar():
        grammar = cd.InputParametersDefinition.delimiter()
        grammar = "a" + grammar + "b"

    invalid = ["a b", "a\n b", "a\n\n b", "a\n \n b", "a \n\n b", "a\n\n\n b"]
    for value in invalid:
        with pytest.raises(pp.ParseException):
            grammar.parse_string(value, True)

    valid = ["a\nb", "a \nb", "a\n  \nb", "a  \n \nb", "a \n\t\nb", "a\n\n\nb"]
    for value in valid:
        assert_equal(grammar.parse_string(value, True).as_list(), ["a", "b"])


def test_custom_value():
    with generate_grammar():
        grammar = cd.InputSectionDefinition.custom_member_grammar(
            lambda value: value[0] not in ["aaa"]
        )
    assert "\n" not in grammar.whiteChars

    check_parse = partial(assert_parse, grammar=lambda: grammar)
    check_invalid = partial(assert_not_valid, grammar=lambda: grammar)

    check_parse("bbb=1", ("bbb", 1))
    check_parse("bbb=1.3", ("bbb", 1.3))
    check_parse("bbb", ("bbb", True))
    check_invalid("aaa")
    check_invalid("aaa=1")

    with generate_grammar():
        grammar = grammar + "a"
    assert_equal(list(parse("bbb=1 a", grammar)), [("bbb", 1), "a"])
    assert_equal(list(parse("bbb=1a a", grammar)), [("bbb", "1a"), "a"])
    check_invalid("bbb=1\na")


def test_dangerous_value():
    definition = cd.InputValueDefinition("aaa", int, is_required=True)
    for allow_dangerous in (False, True):
        with generate_grammar():
            grammar = definition.grammar(allow_dangerous=allow_dangerous)
        assert_parse("aaa=1", ("aaa", 1), grammar)
        if not allow_dangerous:
            assert_not_valid("aaa", grammar)
        for text, value in (("aaa=1.0", 1.0), ("aaa=sss", "sss"), ("aaa={2,3}", np.array([2, 3]))):
            if allow_dangerous:
                actual = grammar.parse_string(text, True)[0]
                assert actual[0] == "aaa"
                assert_equal(actual[1].value, value)
            else:
                assert_not_valid(text, grammar)

    definition = cd.InputValueDefinition("aaa", 2, is_required=True)
    option = definition.create_object()
    option.set_dangerous("AAA")
    assert option.to_string() == "\taaa=AAA"
    option.set_dangerous(None)
    assert option.to_string() == ""


def test_is_required():
    definition = cd.InputParametersDefinition.definition_from_dict(
        {
            "ENERGY": [
                V("E", 1),
                V(
                    "F",
                    int,
                    None,
                    is_required=lambda option: option._parent["E"]() != 2,
                ),
            ]
        }
    )

    parameters = definition.create_object()
    with pytest.raises(DataValidityError):
        parameters.validate()
    energy = parameters.ENERGY
    energy.F = 2
    parameters.validate()
    energy.F = None
    parameters.validate("set")
    with pytest.raises(DataValidityError):
        parameters.validate("setup")
    energy.E = 2
    parameters.validate()
    energy.E = 1
    parameters.validate("set")
    with pytest.raises(DataValidityError):
        parameters.validate("save")

    assert definition.read_from_string("ENERGY E=2").ENERGY.to_dict() == {"E": 2}
    assert definition.read_from_string("ENERGY E=1 F=2").ENERGY.to_dict() == {
        "E": 1,
        "F": 2,
    }
    with pytest.warns(DataValidityError):
        definition.read_from_string("ENERGY E=1")


def test_write_condition():
    definition = cd.InputParametersDefinition.definition_from_dict(
        {"ENERGY": [V("E", 1)]}
    )
    parameters = definition.read_from_file(io.StringIO("ENERGY E=1"))
    assert parameters.to_string() == "ENERGY\n\tE=1\n"

    definition["ENERGY"]["E"].write_condition = lambda option: True
    assert parameters.to_string() == "ENERGY\n\tE=1\n"
    definition["ENERGY"]["E"].write_condition = lambda option: False
    assert parameters.to_string() == "ENERGY\n"
    definition["ENERGY"].write_condition = lambda section: section is parameters["ENERGY"]
    assert parameters.to_string() == "ENERGY\n"
    definition["ENERGY"].write_condition = lambda section: section is not parameters["ENERGY"]
    assert parameters.to_string() == ""


def test_validators():
    definition = V(
        "VALUE",
        1,
        validators=(_validator_warning_if_two, _validator_error_if_three),
    )
    copied = definition.copy()
    assert copied.validators == (_validator_warning_if_two, _validator_error_if_three)
    pickle.dumps(copied)

    root = cd.InputParametersDefinition.definition_from_dict({"CONTROL": [copied]})

    parameters = root.create_object()
    option = parameters.CONTROL.VALUE
    with pytest.warns(DataValidityWarning, match="set: VALUE should not be two") as caught:
        parameters.set(VALUE=2)
    assert len(caught) == 1 and option() == 2
    for retain, report, expected, root_assignment in (
        (None, None, 2, False),
        ("none", "warn", 2, True),
        ("typed", "warn", 3, False),
        ("typed", "raise", 3, True),
    ):
        if retain == "typed" and report == "raise":
            option.set(1)
        policy = {} if retain is None else dict(retain_invalid=retain, report_invalid=report)
        diagnostic = pytest.warns if report == "warn" else pytest.raises
        with diagnostic(DataValidityError, match="set: VALUE must not be three"):
            if root_assignment:
                parameters.set(VALUE=3, **policy)
            else:
                option.set(3, **policy)
        assert option() == expected

    # A retained invalid value can be committed even when both its
    # validation and its post-change hook raise.
    option.set(1)

    def reject(_option):
        raise RuntimeError("hook failed")

    option.add_hook(reject)
    with pytest.raises(DataValidityErrors) as caught:
        option.set(3, retain_invalid="typed", report_invalid="raise")
    validation_error, hook_error = caught.value.exceptions
    assert isinstance(validation_error, DataValidityError)
    assert isinstance(hook_error, PostChangeHookError)
    assert isinstance(hook_error.exceptions[0], RuntimeError)
    assert isinstance(caught.value.subgroup(DataValidityError), DataValidityErrors)
    assert not isinstance(caught.value.subgroup(PostChangeHookError), DataValidityErrors)
    assert option() == 3

    with pytest.warns(DataValidityWarning, match="parse: VALUE should not be two") as caught:
        parameters = root.read_from_string("CONTROL\n\tVALUE=2\n")
    assert len(caught) == 1
    with pytest.warns(DataValidityWarning, match="save: VALUE should not be two") as caught:
        parameters.to_string(validate="save")
    assert len(caught) == 1

    with pytest.warns(DataValidityError, match="parse: VALUE must not be three"):
        invalid = root.read_from_string("CONTROL\n\tVALUE=3\n")
    with pytest.warns(DataValidityError, match="save: VALUE must not be three"):
        found = invalid.check_for_errors()
    assert len(found) == 1 and isinstance(found[0].message, DataValidityError)

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        found = invalid.check_for_errors(print=False)
    assert not caught
    assert len(found) == 1
    assert isinstance(found[0].message, DataValidityError)

    with pytest.raises(DataValidityError, match="parse: VALUE must not be three") as caught:
        invalid.validate("parse", report_invalid="raise")
    assert caught.value.paths == (("CONTROL", "VALUE"),)
    with pytest.raises(ValueError, match="Unknown validation reason"):
        invalid.validate("warning")

    section = cd.InputSectionDefinition(
        "CONTROL",
        [V("VALUE", 1)],
        validators=_section_validator_warning,
    )
    root = cd.InputParametersDefinition(
        [section],
        validators=_root_validator_warning,
        is_optional=True,
        info="root info",
        description="root description",
    )
    root = pickle.loads(pickle.dumps(root.copy()))
    assert root.is_optional is True
    assert root._info == "root info"
    assert root._description == "root description"

    parameters = root.create_object()
    with pytest.warns(
        DataValidityWarning, match="set: section received its runtime object"
    ) as caught:
        parameters.CONTROL.VALUE = 4
    assert len(caught) == 1
    with pytest.warns(
        DataValidityWarning, match="set: root received its runtime object"
    ) as caught:
        parameters.CONTROL.VALUE = 5
    assert len(caught) == 1
    root.validators = (_root_validator_reject_all,)
    with pytest.raises(DataValidityError, match="root validator rejects"):
        parameters.CONTROL.VALUE = 2
    assert parameters.CONTROL.VALUE() == 5

    warning_definition = V(
        "VALUE",
        1,
        warning_condition=_warning_condition_if_two,
    )
    warning_parameters = cd.InputParametersDefinition.definition_from_dict(
        {"CONTROL": [pickle.loads(pickle.dumps(warning_definition.copy()))]}).create_object()
    with pytest.warns(DataValidityWarning, match="set: VALUE should not be two"):
        warning_parameters.CONTROL.VALUE = 2
    with pytest.warns(DataValidityWarning, match="save: VALUE should not be two"):
        warning_parameters.validate("save")


def test_cross_section_validator_for_proposed_values():
    root = cd.InputParametersDefinition(
        [
            cd.InputSectionDefinition("SECTION_A", [V("VALUE", 0)]),
            cd.InputSectionDefinition("SECTION_B", [V("MODE", 0)]),
        ],
        validators=_root_validator_matching_values,
    )
    parameters = root.create_object()

    parameters.set({"SECTION_A.VALUE": 1, "SECTION_B.MODE": 1})
    assert parameters.SECTION_A.VALUE() == 1
    assert parameters.SECTION_B.MODE() == 1

    with pytest.raises(
        DataValidityError, match="values in SECTION_A and SECTION_B must match"
    ):
        parameters.set({"SECTION_A.VALUE": 2, "SECTION_B.MODE": 3})
    assert parameters.SECTION_A.VALUE() == 1
    assert parameters.SECTION_B.MODE() == 1

    parameters.set(SECTION_A={"VALUE": 4}, SECTION_B={"MODE": 4})
    assert parameters.SECTION_A.VALUE() == 4
    assert parameters.SECTION_B.MODE() == 4


@only_complete
def _complete_value_validator(option):
    if option() == 3:
        yield DataValidityWarning("complete warning")
        yield DataValidityError("complete error", path=("CONTROL", "OTHER"))


def test_complete_validator():
    root = cd.InputParametersDefinition.definition_from_dict({
        "CONTROL": [V("VALUE", 1, validators=_complete_value_validator)]
    })
    pickle.dumps(root)
    parameters = root.create_object()
    parameters.CONTROL.VALUE = 3
    parameters.validate("set")
    diagnostics = parameters.CONTROL.VALUE.set(3, setup=True)
    assert parameters.CONTROL.VALUE() == 3
    assert [str(issue) for issue in diagnostics] == ["complete warning", "complete error"]
    assert isinstance(diagnostics[1], DataValidityError)
    with pytest.warns(DataValidityWarning) as caught:
        parsed = root.read_from_string("CONTROL\n\tVALUE=3\n")
    assert [str(issue.message) for issue in caught] == ["complete warning", "complete error"]
    assert parsed.CONTROL.VALUE() == 3
    for why in ("setup", "save"):
        with pytest.warns(DataValidityWarning, match="complete warning"):
            with pytest.raises(DataValidityError, match="complete error") as caught:
                parameters.validate(why)
        assert caught.value.paths == (("CONTROL", "OTHER"),)


def test_named_option_defers_domain_validation():
    from ...common.grammar_types import SetOf, Integer

    for grammar_type, text, expected in (
        (Integer(min=1), "-1", -1),
        (SetOf(Integer(min=1), max_length=1), "{4,5}", [4, 5]),
    ):
        definition = cd.InputParametersDefinition.definition_from_dict({
            "CONTROL": [V("VALUE", grammar_type), V("OTHER", 1)],
        })
        source = "CONTROL VALUE=" + text
        with pytest.warns(DataValidityError) as issues:
            p = definition.read_from_string(source).CONTROL
        assert [issue.message.paths for issue in issues] == [(("CONTROL", "VALUE"),)]
        assert_equal(p.VALUE(), expected)
        assert not p.VALUE.is_dangerous()
        diagnostics = p.OTHER.set(2, setup=True)
        assert p.OTHER() == 2
        assert_equal(p.VALUE(), expected)
        assert any(isinstance(issue, DataValidityError)
                   and issue.paths == (("CONTROL", "VALUE"),) for issue in diagnostics)
        with pytest.raises(DataValidityError):
            p.validate("save")
        with pytest.raises(DataValidityError):
            definition.read_from_string(source, report_invalid="raise")
        with pytest.raises(pp.ParseBaseException):
            V("VALUE", grammar_type, name_in_grammar=False).grammar().parse_string(text, True)

    with pytest.raises(DataValidityError):
        p.VALUE.set([7, 8], setup=True)
    assert_equal(p.VALUE(), [4, 5])
    p.VALUE.set([7, "not an integer"], retain_invalid="adapt")
    p.VALUE.set([0, 7], retain_invalid="adapt", report_invalid="ignore")
    assert_equal(p.VALUE(), [7])
    p.validate("save")


def test_setup_reports_inactive_values_and_empty_required_sections():
    definition = cd.InputParametersDefinition([
        cd.InputSectionDefinition("CONTROL", [
            V("MODE", 1),
            V("VALUE", int, condition=lambda option: option._parent.MODE() == 1),
            V("FILE", str, is_required="save"),
        ]),
        cd.InputSectionDefinition("EMPTY", [V("VALUE", int, is_optional=True)], is_optional=False),
    ])
    parameters = definition.create_object()
    parameters.CONTROL.VALUE = 2
    parameters.CONTROL.MODE = 0

    assert not parameters.validate("set", report_invalid="ignore")
    setup = parameters.validate("setup", report_invalid="ignore")
    assert any(isinstance(issue, DataValidityWarning)
               and not isinstance(issue, DataValidityError)
               and issue.paths == (("CONTROL", "VALUE"),) for issue in setup)
    assert any(isinstance(issue, DataValidityError)
               and "Non-optional section EMPTY" in str(issue) for issue in setup)
    assert not any("CONTROL.FILE" in str(issue) for issue in setup)

    save = parameters.validate("save", report_invalid="ignore")
    assert any("CONTROL.FILE" in str(issue) for issue in save)
    parameters.EMPTY.VALUE = 1
    parameters.CONTROL.MODE = 1
    assert not parameters.validate("setup", report_invalid="ignore")


def test_assignment_with_setup_diagnostics():
    definition = cd.InputParametersDefinition.definition_from_dict({
        "CONTROL": [
            V("VALUE", 1, validators=(_validator_error_if_three, _complete_value_validator)),
            V("REQUIRED", int, is_required=True),
            V("FILE", str, is_required="save"),
        ],
    })
    parameters = definition.create_object()
    diagnostics = parameters.CONTROL.VALUE.set(2, setup=True)
    assert parameters.CONTROL.VALUE() == 2
    assert any("CONTROL.REQUIRED" in str(issue) for issue in diagnostics)
    assert not any("CONTROL.FILE" in str(issue) for issue in diagnostics)
    with pytest.raises(DataValidityError, match="must not be three"):
        parameters.CONTROL.VALUE.set(3, setup=True)
    assert parameters.CONTROL.VALUE() == 2
    with ConfigurationTransaction(parameters, setup=True) as transaction:
        assert parameters.set({"CONTROL": {"REQUIRED": 1}}) is None
        assert transaction.diagnostics is None
    assert transaction.diagnostics == []


def test_assignment_setup_checks_fixed_value_and_visits_validator_once():
    visits = []

    def validator(option, why):
        visits.append(why)

    parameters = cd.InputParametersDefinition.definition_from_dict({
        "CONTROL": [
            V("MODE", 0, validators=validator),
            V("VALUE", 1, is_fixed=lambda option: bool(option._parent.MODE())),
        ],
    }).create_object()
    parameters.CONTROL.VALUE = 2
    visits.clear()
    diagnostics = parameters.CONTROL.MODE.set(1, setup=True)
    assert visits == ["setup"]
    assert any(type(issue) is DataValidityWarning and "is fixed to" in str(issue)
               for issue in diagnostics)
    with pytest.raises(DataValidityError, match="is fixed to"):
        parameters.CONTROL.VALUE.set(3, setup=True)
    assert parameters.CONTROL.VALUE() == 1
    parameters.CONTROL.MODE = 0
    assert parameters.CONTROL.VALUE() == 2
