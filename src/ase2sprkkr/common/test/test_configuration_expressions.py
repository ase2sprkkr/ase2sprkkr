"""Ordered comparisons of effective option values."""
from ase2sprkkr.common.configuration_expressions import ErrorIf, Greater, GreaterEqual
from ase2sprkkr.input_parameters.input_parameters_definitions import (
    InputParametersDefinition, InputSectionDefinition as Section, InputValueDefinition as V,
)


def test_ordered_comparisons():
    p = InputParametersDefinition("example", [
        Section("TASK", [V("A", int, is_optional=True), V("B", int, 1)]),
    ]).create_object()
    gt, ge = Greater("TASK.A", "TASK.B"), GreaterEqual("TASK.A", "TASK.B")
    for value, expected in ((None, (False, False)), (0, (False, False)),
                            (1, (False, True)), (2, (True, True))):
        p.TASK.A.set(value)
        assert (gt(p), ge(p)) == expected
    paths = (("TASK", "A"), ("TASK", "B"))
    validator = ErrorIf(gt, "Invalid bounds", paths=paths)
    assert validator(p.TASK, "set") is None
    assert validator(p.TASK, "save").paths == paths
