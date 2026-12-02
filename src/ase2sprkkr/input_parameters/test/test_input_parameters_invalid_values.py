import io
from contextlib import nullcontext

import numpy as np
import pytest

from ...common import grammar_types as gt
from ...common.configuration_transaction import ConfigurationTransaction
from ...common.generated_configuration_definitions import (
    GeneratedValueDefinition,
    Length,
    NumpyViewDefinition,
)
from ...common.options import CustomOption
from ...common.warnings import DataValidityError, DataValidityErrors
from .. import input_parameters_definitions as cd
from ._test_callbacks import (
    generated_source_length_validator,
    get_cross_section_generated,
    reject_cross_section_two,
    reject_negative_raw_data,
    repeated_validator_reject_two,
    required_in_mode_one,
    set_cross_section_generated,
    validator_error_if_three,
)

V = cd.InputValueDefinition


@pytest.mark.parametrize("value,retain,report,expected,dangerous,message", [
    (-1, "none", "warn", 1, False, "positive"),
    (-1, "typed", "warn", -1, False, "positive"),
    (-1, "typed", "raise", -1, False, "positive"),
    ("not-an-integer", "none", "warn", 1, False, "unsigned integer"),
    ("not-an-integer", "typed", "warn", 1, False, "unsigned integer"),
    ("not-an-integer", "all", "warn", "not-an-integer", True, "unsigned integer"),
    ("not-an-integer", "none", "ignore", 1, False, "unsigned integer"),
])
def test_invalid_value_policy(value, retain, report, expected, dangerous, message):
    parameters = cd.InputParametersDefinition.definition_from_dict(
        {"CONTROL": [V("VALUE", gt.Unsigned(), 1), V("VALID", 1)]}
    ).create_object()
    diagnostic = pytest.raises if report == "raise" else pytest.warns
    with (nullcontext() if report == "ignore" else diagnostic(DataValidityError, match=message)):
        parameters.set(VALUE=value, VALID=2, retain_invalid=retain, report_invalid=report)
    assert parameters.CONTROL.VALUE() == expected
    assert parameters.CONTROL.VALUE.is_dangerous() == dangerous
    if report != "raise":
        assert parameters.CONTROL.VALID() == 2
    if dangerous:
        assert "VALUE=not-an-integer" in parameters.to_string(validate=False)
        copied = parameters.copy(copy_values=True)
        assert copied.CONTROL.VALUE() == expected
        assert copied.CONTROL.VALUE.is_dangerous()


@pytest.mark.parametrize("value,expected", [([-1], [-1]), (["not-an-integer"], [1])])
def test_array_invalid_value_policy(value, expected):
    parameters = cd.InputParametersDefinition.definition_from_dict(
        {"CONTROL": [V("VALUES", gt.Array(gt.Unsigned()), [1])]}
    ).create_object()
    with pytest.warns(DataValidityError, match="positive" if value == [-1] else None):
        parameters.set(VALUES=value, retain_invalid="typed", report_invalid="warn")
    assert np.array_equal(parameters.CONTROL.VALUES(), expected)


@pytest.mark.parametrize("retain,report", [("none", "warn"), ("typed", "raise")])
@pytest.mark.parametrize("required", [False, True])
def test_retention_and_reporting_are_independent(retain, report, required):
    value = V("VALUE", int, None) if required else V("VALUE", 1, validators=validator_error_if_three)
    parameters = cd.InputParametersDefinition.definition_from_dict(
        {"CONTROL": [value]}
    ).create_object()
    option = parameters.CONTROL.VALUE
    option.set(1)
    invalid = None if required else 3
    message = "must have a value" if required else "must not be three"
    diagnostic = pytest.raises if report == "raise" else pytest.warns
    with diagnostic(DataValidityError, match=message):
        if required:
            option.set(invalid, retain_invalid=retain, report_invalid=report)
        else:
            parameters.set(VALUE=invalid, retain_invalid=retain, report_invalid=report)
    assert option() == (1 if retain == "none" else invalid)


def test_strict_batch_collects_all_value_errors_before_raising():
    parameters = cd.InputParametersDefinition.definition_from_dict(
        {
            "CONTROL": [
                V("FIRST", gt.Unsigned(), 1),
                V("SECOND", gt.Unsigned(), 2),
                V("THIRD", int, 3),
                V("FOURTH", int, 4),
            ]
        }
    ).create_object()

    with pytest.raises(DataValidityErrors) as caught:
        parameters.CONTROL.set(
            FIRST=-1,
            SECOND=-2,
            THIRD="not-an-integer",
            FOURTH="also-not-an-integer",
        )

    assert len(caught.value.exceptions) == 4
    assert parameters.CONTROL.FIRST() == 1
    assert parameters.CONTROL.SECOND() == 2
    assert parameters.CONTROL.THIRD() == 3
    assert parameters.CONTROL.FOURTH() == 4


def test_repeated_dictionary_collects_all_errors_atomically():
    parameters = cd.InputParametersDefinition.definition_from_dict(
        {
            "CONTROL": [
                V(
                    "VALUES",
                    gt.Unsigned(),
                    is_optional=True,
                    is_repeated=V.Repeated.DICT,
                )
            ]
        }
    ).create_object()

    with pytest.raises(DataValidityErrors) as caught:
        parameters.CONTROL.VALUES = {1: -1, 2: -2}

    assert len(caught.value.exceptions) == 2
    assert parameters.CONTROL.VALUES(all_values=True) is None


def test_repeated_values_use_invalid_value_policy():
    definition = cd.InputParametersDefinition(
        [
            cd.InputSectionDefinition(
                "ROWS",
                [V("VALUE", gt.Unsigned(), 1)],
                is_repeated=True,
            )
        ]
    )
    parameters = definition.create_object()

    with pytest.warns(DataValidityError, match="positive"):
        parameters.ROWS.set(
            [{"VALUE": -1}],
            retain_invalid="typed",
            report_invalid="warn",
        )
    assert parameters.ROWS[0].VALUE() == -1

    with pytest.warns(DataValidityError, match="unsigned integer"):
        parameters.ROWS.set(
            [{"VALUE": "not-an-integer"}],
            retain_invalid="all",
            report_invalid="warn",
        )
    assert parameters.ROWS[0].VALUE() == "not-an-integer"
    assert parameters.ROWS[0].VALUE.is_dangerous()


def test_invalid_dotted_paths_are_atomic_and_simple_custom_paths_remain_supported():
    section = cd.InputSectionDefinition("CONTROL", [V("KNOWN", 1)])
    section.custom_class = CustomOption.factory(V, int)
    parameters = cd.InputParametersDefinition([section]).create_object()

    original = parameters.CONTROL
    with pytest.raises(TypeError, match="already in"):
        parameters.set({"CONTROL": 2}, unknown="add")
    assert parameters.CONTROL is original

    # An unknown dotted member must not be installed inside a section.
    with pytest.raises(KeyError, match="dotted path"):
        parameters.CONTROL.set({"EXTRA.CHILD": 1}, unknown="add")
    assert "EXTRA" not in parameters.CONTROL

    # The same rule holds for unknown root paths.
    with pytest.raises(KeyError, match="EXTRA.VALUE"):
        parameters.get_member("EXTRA.VALUE")
    assert list(parameters.get_members("EXTRA.VALUE")) == []
    with pytest.raises(KeyError, match="dotted path"):
        parameters.set("EXTRA.VALUE", 2, unknown="add")
    assert "EXTRA" not in parameters

    # A path beyond an existing option must not resolve or create a child.
    with pytest.raises(KeyError, match="CONTROL.KNOWN.CHILD"):
        parameters.get_member("CONTROL.KNOWN.CHILD")
    assert list(parameters.get_members("CONTROL.KNOWN.CHILD")) == []
    with pytest.raises(KeyError, match="CONTROL.KNOWN.CHILD"):
        parameters.set("CONTROL.KNOWN.CHILD", 2, unknown="add")
    assert parameters.CONTROL.KNOWN() == 1

    # A non-dotted custom member remains supported after the rejected attempts.
    parameters.set({"EXTRA": {"VALUE": 2}}, unknown="add")
    assert parameters.EXTRA.VALUE() == 2


def test_failed_read_rolls_back_clear_and_parsed_values_together():
    def reject_parsed_two(_root, values, why):
        if why == "parse" and values["CONTROL"]["VALUE"]() == 2:
            raise RuntimeError("parsed value rejected")

    definition = cd.InputParametersDefinition(
        [cd.InputSectionDefinition("CONTROL", [V("VALUE", 0)])],
        validators=reject_parsed_two,
    )
    parameters = definition.create_object()
    parameters.CONTROL.VALUE = 1

    with pytest.raises(RuntimeError, match="parsed value rejected"):
        parameters.read_from_file(io.StringIO("CONTROL\n\tVALUE=2\n"))

    assert parameters.CONTROL.VALUE() == 1
    assert parameters._parsed_values is None
    assert parameters.CONTROL._parsed_values is None


def test_clear_is_validated_and_rolled_back():
    def reject_missing(option, values, _why):
        if option() is None:
            return DataValidityError("missing value rejected")

    definition = cd.InputParametersDefinition.definition_from_dict(
        {
            "CONTROL": [
                V(
                    "FIRST",
                    int,
                    None,
                    is_optional=True,
                    is_required=False,
                    validators=reject_missing,
                ),
                V("SECOND", 1),
            ]
        }
    )
    parameters = definition.create_object()
    parameters.CONTROL.FIRST = 1

    for clear in (parameters.CONTROL.FIRST.clear, parameters.CONTROL.clear):
        with pytest.raises(DataValidityError, match="missing value rejected"):
            clear()
        assert parameters.CONTROL.FIRST() == 1
        assert parameters.CONTROL.SECOND() == 1

    required_definition = cd.InputParametersDefinition.definition_from_dict(
        {"CONTROL": [V("REQUIRED", int, None, is_required=True)]}
    )
    required = required_definition.create_object()
    for value, clear in ((1, required.CONTROL.clear), (2, lambda: required.CONTROL.REQUIRED.set(None))):
        required.CONTROL.REQUIRED = value
        with pytest.raises(DataValidityError, match="must have a value"):
            clear()
        assert required.CONTROL.REQUIRED() == value


def test_container_clear_skips_generated_setters():
    generated_clears = []

    def get_generated(section, key=None):
        return section["SOURCE"]()

    def set_generated(section, value, key=None):
        generated_clears.append(value)
        transaction = ConfigurationTransaction.current(section)
        section["SOURCE"].stage(transaction, value)

    definition = cd.InputParametersDefinition.definition_from_dict(
        {
            "CONTROL": [
                V("SOURCE", int, None, is_optional=True),
                GeneratedValueDefinition("GENERATED", get_generated, set_generated),
            ]
        }
    )
    parameters = definition.create_object()
    assert parameters.CONTROL.GENERATED() is None
    parameters.CONTROL.GENERATED.set(1)
    assert parameters.CONTROL.SOURCE() == 1
    assert parameters.CONTROL.GENERATED() == 1
    assert generated_clears == [1]
    generated_clears.clear()

    parameters.CONTROL.clear()
    assert parameters.CONTROL.SOURCE() is None
    assert generated_clears == []

    parameters.CONTROL.SOURCE = 2
    parameters.CONTROL.GENERATED.clear()
    assert parameters.CONTROL.SOURCE() is None
    assert generated_clears == [None]


def test_repeated_clear_is_validated_and_rolled_back():
    def reject_empty(_root, values, _why):
        if len(values["ROWS"]) == 0:
            return DataValidityError("empty rows rejected")

    definition = cd.InputParametersDefinition(
        [
            cd.InputSectionDefinition(
                "ROWS",
                [V("VALUE", 1)],
                is_repeated=True,
            )
        ],
        validators=reject_empty,
    )
    parameters = definition.create_object()
    assert parameters.ROWS.as_dict(False) is None
    parameters.ROWS.set([{"VALUE": 2}])

    with pytest.raises(DataValidityError, match="empty rows rejected"):
        parameters.ROWS.clear()

    assert len(parameters.ROWS) == 1
    assert parameters.ROWS[0].VALUE() == 2


def test_unconditional_required_values_are_save_time_completeness_checks():
    disabled = cd.InputSectionDefinition("DISABLED", [V("REQUIRED", int, None)])
    disabled.condition = lambda _definition, _container: False
    definition = cd.InputParametersDefinition([
        cd.InputSectionDefinition("CONTROL", [V("REQUIRED", int, None), V("OTHER", 1)]),
        disabled,
    ])
    parameters = definition.create_object()

    parameters.CONTROL.OTHER = 2
    assert parameters.CONTROL.OTHER() == 2
    with pytest.raises(DataValidityError, match="REQUIRED"):
        parameters.validate("save")
    parameters.CONTROL.REQUIRED = 1
    parameters.validate("save")


def test_repeated_and_generated_sets_are_transactional():
    repeated = cd.InputParametersDefinition(
        [
            cd.InputSectionDefinition(
                "ROWS",
                [V("VALUE", 0)],
                is_repeated=True,
                validators=repeated_validator_reject_two,
            )
        ]
    ).create_object()
    repeated.ROWS.set([{"VALUE": 1}])
    for set_rows in (repeated.ROWS.set, lambda rows: repeated.set(ROWS=rows)):
        with pytest.raises(DataValidityError, match="repeated VALUE must not be two"):
            set_rows([{"VALUE": 2}])
        assert repeated.ROWS[0].VALUE() == 1

    generated = cd.InputParametersDefinition.definition_from_dict(
        {
            "CONTROL": [
                V("NVALUES", Length("VALUES", default_values=1)),
                V("VALUES", gt.Array(int), is_optional=True),
            ]
        }
    )
    generated.validators = (generated_source_length_validator,)
    parameters = generated.create_object()
    parameters.CONTROL.NVALUES = 1
    with pytest.raises(DataValidityError, match="generated setter produced too many values"):
        parameters.CONTROL.NVALUES = 2
    assert np.array_equal(parameters.CONTROL.VALUES(), [1])


@pytest.mark.parametrize("dictionary", [False, True])
def test_repeated_set_replaces_or_merges_values(dictionary):
    value = V("VALUE", 0)

    def validate_parsed(option):
        parsed = getattr(option._container, "_parsed_values", None)
        if option() == 3 and parsed is None:
            raise RuntimeError("new row has no parse metadata")
        if parsed is not None and parsed["VALUE"] != option():
            raise RuntimeError("parse metadata belongs to another row")

    parameters = cd.InputParametersDefinition([
        cd.InputSectionDefinition("ROWS", [value, V("OTHER", 0)],
                                  is_repeated=V.Repeated.DICT_SECTION if dictionary else True)
    ]).create_object()
    rows = parameters.ROWS
    initial = [{"VALUE": 1, "OTHER": 10}, {"VALUE": 2}]
    update = [{"VALUE": 3}]

    def values(items):
        return dict(enumerate(items, 1)) if dictionary else items

    def snapshot():
        return [(rows[i].VALUE(), rows[i].OTHER()) for i in rows]

    rows.set(values(initial))
    rows.set(values(update))
    assert snapshot() == [(3, 0)]
    if dictionary:
        assert list(rows) == [1]
    rows.set(values(initial))
    if not dictionary:
        value.validate_parsed = validate_parsed
    rows.set(values(update), merge=True, **({} if dictionary else {"validation_reason": "parse"}))
    assert snapshot() == ([(3, 10), (2, 0)] if dictionary else [(1, 10), (2, 0), (3, 0)])
    if dictionary:
        assert list(rows) == [1, 2]
        rows._definition.validators = (repeated_validator_reject_two,)
        with pytest.raises(DataValidityError, match="repeated VALUE must not be two"):
            rows.set({1: {"VALUE": 2}}, merge=True)
        assert list(rows) == [1, 2]
        assert snapshot() == [(3, 10), (2, 0)]


@pytest.mark.parametrize("repeated", [False, True])
def test_generated_setter_uses_mutable_cross_section_proposal(repeated):
    name = "ROWS" if repeated else "SECTION_A"
    definition = cd.InputParametersDefinition(
        [
            cd.InputSectionDefinition(
                name,
                [GeneratedValueDefinition("GENERATED", get_cross_section_generated,
                                          set_cross_section_generated)],
                is_repeated=repeated,
            ),
            cd.InputSectionDefinition("SECTION_B", [V("VALUE", 0)]),
        ],
        validators=reject_cross_section_two,
    )
    parameters = definition.create_object()
    if repeated:
        parameters.ROWS.set([{"GENERATED": 1}])
        assert len(parameters.ROWS) == 1
    else:
        parameters.SECTION_A.GENERATED = 1
        assert parameters.SECTION_A.GENERATED() == 1
    assert parameters.SECTION_B.VALUE() == 1

    with pytest.raises(DataValidityError, match="cross-section generated value must not be two"):
        if repeated:
            parameters.ROWS.set([{"GENERATED": 2}, {"GENERATED": 2}])
        else:
            parameters.SECTION_A.GENERATED = 2
    assert parameters.SECTION_B.VALUE() == 1
    if repeated:
        assert len(parameters.ROWS) == 1


def test_generated_numpy_view_mutates_without_rollback():
    definition = cd.InputParametersDefinition(
        [
            cd.InputSectionDefinition(
                "DATA",
                [
                    V("RAW", gt.Array(float), is_optional=True),
                    NumpyViewDefinition("VIEW", "RAW"),
                ],
            )
        ],
        validators=reject_negative_raw_data,
    )
    parameters = definition.create_object()
    parameters.DATA.RAW = [1.0, 2.0, 3.0]

    with pytest.raises(ValueError):
        parameters.DATA.VIEW[:] = [4.0, 5.0]
    assert np.array_equal(parameters.DATA.RAW(), [1.0, 2.0, 3.0])

    with pytest.raises(DataValidityError, match="raw data must not be negative"):
        parameters.DATA.VIEW[1] = -2.0
    assert np.array_equal(parameters.DATA.RAW(), [1.0, -2.0, 3.0])


def test_missing_sections_are_validation_results():
    definition = cd.InputParametersDefinition(
        [cd.InputSectionDefinition("REQUIRED", [V("VALUE", int, None)], is_optional=False)]
    )
    found = definition.create_object().check_for_errors(print=False)
    assert any(
        isinstance(issue.message, DataValidityError)
        and "Non-optional section REQUIRED" in str(issue.message)
        for issue in found
    )
