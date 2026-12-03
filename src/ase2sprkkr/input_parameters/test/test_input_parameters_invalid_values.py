from contextlib import nullcontext

import numpy as np
import pytest

from ...common import grammar_types as gt
from ...common.configuration_transaction import ConfigurationTransaction
from ...common.generated_configuration_definitions import (
    GeneratedValueDefinition,
    NumpyViewDefinition,
)
from ...common.warnings import DataValidityError, DataValidityErrors
from .. import input_parameters_definitions as cd
from ._test_callbacks import (
    get_cross_section_generated,
    reject_cross_section_two,
    reject_negative_raw_data,
    repeated_validator_reject_two,
    required_in_mode_one,
    set_cross_section_generated,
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


def test_strict_batch_and_repeated_dictionary_collect_all_errors_atomically():
    parameters = cd.InputParametersDefinition.definition_from_dict({
        "CONTROL": [
            V("FIRST", gt.Unsigned(), 1), V("SECOND", gt.Unsigned(), 2),
            V("THIRD", int, 3), V("FOURTH", int, 4),
            V("VALUES", gt.Unsigned(), is_optional=True, is_repeated=V.Repeated.DICT),
        ]
    }).create_object()
    section = parameters.CONTROL
    with pytest.raises(DataValidityErrors) as caught:
        section.set(FIRST=-1, SECOND=-2, THIRD="not-an-integer", FOURTH="also-not-an-integer")
    assert len(caught.value.exceptions) == 4
    assert (section.FIRST(), section.SECOND(), section.THIRD(), section.FOURTH()) == (1, 2, 3, 4)

    with pytest.raises(DataValidityErrors) as caught:
        section.VALUES = {1: -1, 2: -2}
    assert len(caught.value.exceptions) == 2
    assert section.VALUES(all_values=True) is None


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

    # A required value is checked on save, not on unrelated assignments.
    disabled = cd.InputSectionDefinition("DISABLED", [V("REQUIRED", int, None)])
    disabled.condition = lambda _definition, _container: False
    required = cd.InputParametersDefinition([
        cd.InputSectionDefinition("CONTROL", [V("REQUIRED", int, None, is_required=True), V("OTHER", 1)]),
        disabled,
    ]).create_object()
    required.CONTROL.OTHER = 2
    assert required.CONTROL.OTHER() == 2
    with pytest.raises(DataValidityError, match="REQUIRED"):
        required.validate("save")
    option = required.CONTROL.REQUIRED
    option.set(1)
    required.validate("save")
    for clear in (required.CONTROL.clear, lambda: option.set(None)):
        with pytest.raises(DataValidityError, match="must have a value"):
            clear()
        assert option() == 1
    with pytest.warns(DataValidityError, match="must have a value"):
        option.set(None, retain_invalid="none", report_invalid="warn")
    assert option() == 1
    with pytest.raises(DataValidityError, match="must have a value"):
        option.set(None, retain_invalid="typed", report_invalid="raise")
    assert option() is None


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

    if not dictionary:
        assert rows.as_dict(False) is None
        rows._definition.validators = (repeated_validator_reject_two,)
        rows.set([{"VALUE": 1}])
        for setter in (rows.set, lambda entries: parameters.set(ROWS=entries)):
            with pytest.raises(DataValidityError, match="repeated VALUE must not be two"):
                setter([{"VALUE": 2}])
            assert snapshot() == [(1, 0)]
        rows._definition.validators = ()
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
    if not dictionary:
        def reject_empty(_root, values, _why):
            if len(values["ROWS"]) == 0:
                return DataValidityError("empty rows rejected")

        parameters._definition.validators = (reject_empty,)
        with pytest.raises(DataValidityError, match="empty rows rejected"):
            rows.clear()
        assert snapshot() == [(1, 10), (2, 0), (3, 0)]
    else:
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
