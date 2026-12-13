from glob import has_magic
from pathlib import Path

import numpy as np
import pyparsing as pp
import pytest

from ...common.grammar import GrammarPool
from ...common.warnings import DataValidityError
from ..input_parameters import InputParameters


def as_array(value):
    return np.atleast_1d(value)


def parse(text, grammar):
    if not isinstance(grammar, (pp.ParserElement, GrammarPool)):
        grammar = grammar()
    return grammar.parse_string(text, True)


def assert_equal(actual, expected):
    np.testing.assert_equal(actual, expected)


def assert_parse(text, expected, grammar):
    result = parse(text, grammar).as_list()
    assert len(result) == 1
    actual = result[0]
    if hasattr(actual, "to_dict"):
        actual = actual.to_dict()
    assert_equal(actual, expected)


def assert_not_valid(text, grammar):
    with pytest.raises(pp.ParseBaseException):
        parse(text, grammar)


def native_parameters(task, potfil="Fe.pot"):
    p = InputParameters.create(task)
    p.CONTROL.POTFIL = potfil
    return p


def assert_invalid_configuration(parameters, values, *, match=None):
    """Reject a change to an otherwise valid configuration, at set or save."""
    parameters.validate("save")
    with pytest.raises((DataValidityError, ValueError), match=match):
        parameters.set(values)
        parameters.validate("save")


def assert_native_file_kinds(files):
    """Wildcard names in native output declarations must be collected as patterns."""
    for file in files:
        if file.kind != "directory":
            assert file.kind == ("pattern" if has_magic(Path(file.pathname).name) else "file"), file.pathname
