import numpy as np
import pytest

from ...common import grammar_types as gt
from ...common.backward_compatibility import ExceptionGroup
from ...common.configuration_transaction import (
    ConfigurationTransaction,
    PostChangeHookError,
)
from ...common.options import CustomOption
from ...common.warnings import DataValidityError, DataValidityErrors
from .. import input_parameters_definitions as cd
from ._test_callbacks import validator_error_if_three as _validator_error_if_three

V = cd.InputValueDefinition


@pytest.mark.parametrize("mode", ["scalar", "batch", "numbered"])
def test_transaction_converts_each_value_once(mode):
    members = [V("FIRST", 1), V("VALUE", 1)] if mode != "numbered" else [
        V("VALUE", int, is_repeated=V.Repeated.DICT)]
    parameters = cd.InputParametersDefinition.definition_from_dict({"CONTROL": members}).create_object()
    option = parameters.CONTROL.VALUE
    original = option._definition.convert_value
    converted = []

    def convert(option, value, item=False):
        converted.append(value)
        return original(option, value, item)

    option._definition.convert_value = convert
    if mode == "batch":
        parameters.CONTROL.set(FIRST=2, VALUE=7)
        assert parameters.CONTROL.FIRST() == 2
    elif mode == "scalar":
        option.set(7)
    else:
        option[1] = 7
    assert converted == [7]
    assert (option[1] if mode == "numbered" else option()) == 7


def test_post_change_hook_errors_are_aggregated_after_commit():
    definition = cd.InputParametersDefinition.definition_from_dict(
        {"CONTROL": [V("FIRST", 1), V("SECOND", 1)]}
    )
    parameters = definition.create_object()
    observed = []

    def reject_first(option):
        observed.append((option.name, ConfigurationTransaction.current(option)))
        parameters.CONTROL.SECOND.set(3)

    def reject_second(option):
        observed.append((option.name, ConfigurationTransaction.current(option)))
        raise ValueError("second hook failed")

    parameters.CONTROL.FIRST.add_hook(reject_first)
    parameters.CONTROL.SECOND.add_hook(reject_second)

    with pytest.raises(PostChangeHookError, match="already committed") as caught:
        parameters.CONTROL.set(FIRST=2, SECOND=2)

    assert observed == [("FIRST", None), ("SECOND", None)]
    assert [type(error) for error in caught.value.exceptions] == [
        RuntimeError,
        ValueError,
    ]
    assert "post-change hooks" in str(caught.value.exceptions[0])
    assert isinstance(caught.value, ExceptionGroup)
    assert parameters.CONTROL.FIRST() == 2
    assert parameters.CONTROL.SECOND() == 2
    assert ConfigurationTransaction.current(parameters.CONTROL.FIRST) is None
    parameters.CONTROL.FIRST.add_hook(None)
    parameters.CONTROL.FIRST.set(3)
    assert parameters.CONTROL.FIRST() == 3


def test_validation_and_post_change_hook_errors_are_reported_together():
    definition = cd.InputParametersDefinition.definition_from_dict(
        {"CONTROL": [V("VALUE", 1, validators=_validator_error_if_three)]}
    )
    parameters = definition.create_object()

    def reject(_option):
        raise RuntimeError("hook failed")

    parameters.CONTROL.VALUE.add_hook(reject)

    with pytest.raises(DataValidityErrors) as caught:
        parameters.CONTROL.VALUE.set(
            3,
            retain_invalid="typed",
            report_invalid="raise",
        )

    validation_error, hook_error = caught.value.exceptions
    assert isinstance(validation_error, DataValidityError)
    assert isinstance(hook_error, PostChangeHookError)
    assert isinstance(hook_error.exceptions[0], RuntimeError)
    assert isinstance(caught.value.subgroup(DataValidityError), DataValidityErrors)
    assert not isinstance(caught.value.subgroup(PostChangeHookError), DataValidityErrors)
    assert parameters.CONTROL.VALUE() == 3


def test_failed_indexed_array_hook_does_not_roll_back_value():
    definition = cd.InputParametersDefinition.definition_from_dict(
        {"CONTROL": [V("VALUES", gt.Array(int), [1, 2])]}
    )
    parameters = definition.create_object()
    second = definition.create_object()

    def reject(_option):
        raise RuntimeError("hook rejected indexed assignment")

    parameters.CONTROL.VALUES.add_hook(reject)

    with pytest.raises(PostChangeHookError, match="already committed"):
        parameters.CONTROL.VALUES[0] = 9

    assert np.array_equal(parameters.CONTROL.VALUES(), [9, 2])
    assert parameters.CONTROL.VALUES.is_set()
    assert np.array_equal(second.CONTROL.VALUES(), [1, 2])
    assert np.array_equal(definition["CONTROL"]["VALUES"].default_value, [1, 2])
    option = second.CONTROL.VALUES
    option.result = np.array([3, 4])
    option[0] = 8
    assert option.is_set()
    np.testing.assert_array_equal(option(), [8, 4])
    np.testing.assert_array_equal(option.result, [8, 4])


def test_transaction_mutation_requires_context():
    definition = cd.InputParametersDefinition.definition_from_dict(
        {"CONTROL": [V("VALUE", 1)]}
    )
    parameters = definition.create_object()
    transaction = ConfigurationTransaction(parameters)
    with pytest.raises(DataValidityError):
        with transaction:
            parameters.CONTROL.VALUE.stage(transaction, "not an integer")
    assert parameters.CONTROL.VALUE() == 1

    with pytest.raises(RuntimeError, match="context manager"):
        parameters.CONTROL.VALUE.stage(transaction, 2)
    assert parameters.CONTROL.VALUE() == 1

    with transaction:
        parameters.CONTROL.VALUE.stage(transaction, 2)
    assert parameters.CONTROL.VALUE() == 2

    with pytest.raises(RuntimeError, match="context manager"):
        parameters.CONTROL.VALUE.stage(transaction, 3)
    assert parameters.CONTROL.VALUE() == 2

    with pytest.raises(RuntimeError, match="abort"):
        with transaction:
            parameters.CONTROL.VALUE.stage(transaction, 3)
            assert parameters.CONTROL.VALUE() == 3
            raise RuntimeError("abort")
    assert parameters.CONTROL.VALUE() == 2

    with transaction:
        parameters.CONTROL.VALUE.stage(transaction, 3)
    assert parameters.CONTROL.VALUE() == 3

    with transaction:
        parameters.CONTROL.VALUE.stage(transaction, 4)
        transaction.abort()
    assert parameters.CONTROL.VALUE() == 3


@pytest.mark.parametrize("caught", [False, True])
def test_nested_set_rollback(caught):
    def reject_two(option, values, _why):
        if option() == 2:
            return DataValidityError("two rejected")

    parameters = cd.InputParametersDefinition.definition_from_dict(
        {"CONTROL": [V("FIRST", 1), V("SECOND", 1, validators=reject_two)]}
    ).create_object()

    if caught:
        with ConfigurationTransaction(parameters):
            parameters.CONTROL.FIRST.set(2)
            with pytest.raises(DataValidityError, match="two rejected"):
                parameters.CONTROL.SECOND.set(2)
    else:
        with pytest.raises(DataValidityError, match="two rejected"):
            with ConfigurationTransaction(parameters):
                parameters.CONTROL.FIRST.set(2)
                parameters.CONTROL.SECOND.set(2)

    assert parameters.CONTROL.FIRST() == (2 if caught else 1)
    assert parameters.CONTROL.SECOND() == 1


def test_savepoint_rollback_and_coalesced_hooks():
    parameters = cd.InputParametersDefinition.definition_from_dict(
        {"CONTROL": [V("FIRST", 1), V("SECOND", 1)]}
    ).create_object()
    first, second = parameters.CONTROL.FIRST, parameters.CONTROL.SECOND
    calls = []
    for option in (first, second):
        option.add_hook(lambda option: calls.append((option.name, option(), ConfigurationTransaction.current(option))))

    with ConfigurationTransaction.use(parameters) as transaction:
        assert ConfigurationTransaction.current(parameters) is transaction
        with ConfigurationTransaction.use(parameters.CONTROL) as nested:
            assert nested is transaction
            first.set(2)
        assert ConfigurationTransaction.current(parameters.CONTROL) is transaction
        first.stage(transaction, 3)
        with pytest.raises(RuntimeError, match="abort savepoint"):
            with transaction.savepoint():
                first.stage(transaction, 4)
                second.stage(transaction, 5)
                raise RuntimeError("abort savepoint")
        assert (first(), second()) == (3, 1)
        with transaction.savepoint() as savepoint:
            second.stage(transaction, 6)
            savepoint.rollback()
    assert (first(), second()) == (3, 1)
    assert calls == [("FIRST", 3, None)]
    assert ConfigurationTransaction.current(parameters) is None


def test_unknown_member_is_validated_before_commit():
    section = cd.InputSectionDefinition("CONTROL", [V("KNOWN", 1)])
    section.custom_class = CustomOption.factory(V, int)
    definition = cd.InputParametersDefinition([section])
    parameters = definition.create_object()

    with pytest.raises(DataValidityError):
        parameters.CONTROL.set({"KNOWN": 2, "EXTRA": "not-an-integer"}, unknown="add")
    assert parameters.CONTROL.KNOWN() == 1
    assert "EXTRA" not in parameters.CONTROL
    parameters.CONTROL.set({"EXTRA": "not-an-integer"}, unknown="add",
                           retain_invalid="none", report_invalid="ignore")
    assert "EXTRA" not in parameters.CONTROL

    def reject_extra(_root, values, _why):
        if "EXTRA" in values["CONTROL"]:
            return DataValidityError("custom member rejected")

    definition.validators = (reject_extra,)
    with pytest.raises(DataValidityError, match="custom member rejected"):
        parameters.CONTROL.add("EXTRA", 2)
    assert "EXTRA" not in parameters.CONTROL


def test_only_custom_sections_and_values_can_be_removed():
    parameters = cd.InputParametersDefinition.definition_from_dict(
        {"CONTROL": [V("KNOWN", 1)]}
    ).create_object()
    parameters.CONTROL.add("EXTRA", 2)
    parameters.add("CUSTOM", {"X": 3})
    assert parameters.CONTROL.EXTRA() == 2
    assert parameters.CUSTOM.X() == 3

    with pytest.raises(KeyError):
        parameters.CONTROL.remove_member("KNOWN")
    with pytest.raises(KeyError):
        parameters.remove_member("CONTROL")
    assert parameters.CONTROL.KNOWN() == 1

    parameters.CONTROL.EXTRA.remove()
    parameters.CUSTOM.remove()
    assert "EXTRA" not in parameters.CONTROL
    assert "CUSTOM" not in parameters
    with pytest.raises(AttributeError):
        _ = parameters.CONTROL.EXTRA
    with pytest.raises(AttributeError):
        _ = parameters.CUSTOM

    parameters.CONTROL.add("EXTRA", 4)
    parameters.add("CUSTOM", {"X": 5})
    assert parameters.CONTROL.EXTRA() == 4
    assert parameters.CUSTOM.X() == 5
