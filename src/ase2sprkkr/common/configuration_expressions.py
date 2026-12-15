"""Composable, pickleable callbacks over a runtime configuration.

Value paths are relative to the configuration root. A string supplied as
either operand of an ordered comparison, the first operand of Equal or In,
the first operand of Contains, or the source of First denotes a value path. Other strings are literal
values. Missing options and excluded dangerous values evaluate to None.
Callables receive the current runtime item.
"""

from functools import partial
from operator import eq, ge, gt

from .dangerous_values import DangerousValue
from .warnings import DataValidityError


def evaluate(value, item):
    """Evaluate a callable on the runtime item, or return a literal unchanged."""
    return value(item) if callable(value) else value


def _expression(function, description, *args, **kwargs):
    expression = partial(function, *args, **kwargs)
    expression.__doc__ = description
    return expression


def _describe(value):
    if callable(value):
        return getattr(value, "__doc__", None) or "<function>"
    return str(value)


def _value(path, item, *, allow_dangerous, default):
    try:
        option = item._root[path]
    except KeyError:
        if default is ...:
            raise
        return default
    return option(allow_dangerous=allow_dangerous)


def Value(path, *, allow_dangerous=False, default=None):
    """Create an expression reading an effective option value.

    Parameters
    ----------
    path : str
        Root-relative dotted option path.
    allow_dangerous : bool, optional
        Whether to include dangerous values. By default, they evaluate to None.
    default : object, optional
        Value returned if the option path does not exist (None by default).
        Pass ... to raise KeyError instead.

    Returns
    -------
    callable
        Expression accepting the current runtime configuration item.
    """
    return _expression(_value, path, tuple(path.split(".")),
                       allow_dangerous=allow_dangerous, default=default)


def _is_set(path, item, *, explicit, allow_dangerous, expected):
    try:
        option = item._root[path]
    except KeyError:
        return False
    if explicit:
        if not allow_dangerous and option.is_dangerous():
            return False
        present = option.is_set()
    else:
        value = option(unpack=False)
        if not allow_dangerous and isinstance(value, DangerousValue):
            return False
        present = DangerousValue.unwrap(value) is not None
    return present == expected


def IsSet(path, *, explicit=False, allow_dangerous=False):
    """Test whether an option has a value.

    Parameters
    ----------
    path : str
        Root-relative dotted option path. Missing paths do not match.
    explicit : bool, optional
        Test stored presence instead of the effective value, without
        evaluating defaults or results.
    allow_dangerous : bool, optional
        Whether dangerous values count as set.

    Returns
    -------
    callable
        Predicate accepting the current runtime configuration item.
    """
    description = f"{path} is {'explicitly ' if explicit else ''}set"
    return _expression(_is_set, description, tuple(path.split(".")),
                       explicit=explicit, allow_dangerous=allow_dangerous, expected=True)


def NotSet(path, *, explicit=False, allow_dangerous=False):
    """Test whether an existing option has no value.

    Accepts the same options as IsSet. Unlike Not(IsSet(...)), missing paths
    and excluded dangerous values do not match.
    """
    description = f"{path} is {'explicitly ' if explicit else ''}unset"
    return _expression(_is_set, description, tuple(path.split(".")),
                       explicit=explicit, allow_dangerous=allow_dangerous, expected=False)


def _source(value):
    return Value(value) if isinstance(value, str) else value


def _compare(op, left, right, item):
    return bool(op(evaluate(left, item), evaluate(right, item)))


def Equal(left, right):
    """Compare scalar values; a string on the left denotes an option path.

    Missing and unset values compare as None.
    """
    left = _source(left)
    return _expression(_compare, f"{_describe(left)} == {_describe(right)}", eq, left, right)


def _ordered_compare(op, left, right, item):
    left = evaluate(left, item)
    right = evaluate(right, item)
    return left is not None and right is not None and bool(op(left, right))


def _ordered_comparison(op, symbol, left, right):
    left, right = _source(left), _source(right)
    return _expression(_ordered_compare, f"{_describe(left)} {symbol} {_describe(right)}",
                       op, left, right)


def Greater(left, right):
    """Test left > right; strings denote paths, unset operands do not match."""
    return _ordered_comparison(gt, ">", left, right)


def GreaterEqual(left, right):
    """Test left >= right; strings denote paths, unset operands do not match."""
    return _ordered_comparison(ge, ">=", left, right)


def _in(value, values):
    return value is not None and values is not None and value in values


def In(value, values):
    """Test membership of an effective scalar value in a collection.

    Parameters
    ----------
    value : str or callable or object
        Root-relative option path, expression, or literal value.
        Missing paths, unset values and excluded dangerous values do not match.
    values : collection or callable
        Collection of allowed values, or an expression returning it.

    Returns
    -------
    callable
        Predicate accepting the current runtime configuration item.
    """
    value = _source(value)
    return _expression(_compare, f"{_describe(value)} in {_describe(values)}", _in, value, values)


def Contains(values, value):
    """Test whether a collection contains a value; missing collections do not match.

    A string collection denotes an option path; a string value is literal.
    """
    values = _source(values)
    return _expression(_compare, f"{_describe(values)} contains {_describe(value)}",
                       _in, value, values)


def _first(source, fallback, item):
    values = evaluate(source, item)
    if values is None or len(values) == 0:
        return evaluate(fallback, item)
    return values[0]


def First(source, fallback=None):
    """Create an expression returning the first element of a sequence.

    Parameters
    ----------
    source : str or callable or sequence
        Root-relative option path, expression, or literal sequence.
    fallback : object or callable, optional
        Value or expression used when the sequence is missing or empty.

    Returns
    -------
    callable
        Expression accepting the current runtime configuration item.
    """
    source = _source(source)
    return _expression(_first, f"First of {_describe(source)}", source, fallback)


def _if(condition, yes, no, item):
    return evaluate(yes if evaluate(condition, item) else no, item)


def If(condition, yes, no):
    """Evaluate only the selected branch; literal strings stay literal."""
    description = _describe(condition)
    if yes is None:
        description = None if no is None else f"{_describe(no)} (unless {description})"
    elif no is None:
        description = f"{_describe(yes)} (if {description})"
    else:
        description = f"{_describe(yes)} (if {description}, otherwise {_describe(no)})"
    return _expression(_if, description, condition, yes, no)


def Not(condition):
    return If(condition, False, True)


def _not_in(value, values):
    return value is not None and values is not None and value not in values


def NotIn(value, values):
    """Test nonmembership of known values; missing operands do not match.

    Unlike Not(In(...)), unset, missing and excluded dangerous values are false.
    """
    value = _source(value)
    return _expression(_compare, f"{_describe(value)} not in {_describe(values)}",
                       _not_in, value, values)


def _logical(op, terms, item):
    return op(evaluate(term, item) for term in terms)


def And(*terms):
    return _expression(_logical, " and ".join(f"({_describe(term)})" for term in terms), all, terms)


def Or(*terms):
    return _expression(_logical, " or ".join(f"({_describe(term)})" for term in terms), any, terms)


def _warn_if(condition, message, option, why):
    if (why != "set" or option.is_being_edited()) and condition(option):
        return message


def WarnIf(condition, message):
    """Create an option warning when a predicate holds.

    Warn during editing of the option and during complete validation.
    """
    return partial(_warn_if, condition, message)


def _error_if(condition, message, item, why, *, path, paths):
    if why != "set" and condition(item):
        return DataValidityError(message, path=path, paths=paths, complete_only=True)


def ErrorIf(condition, message, *, path=None, paths=None):
    """Create a semantic error on complete validation when a predicate holds."""
    return partial(_error_if, condition, message, path=path, paths=paths)


def RequireGreater(a, b, message=None, *, allow_equal=False):
    """Require a > b (or a >= b) for two known scalar option values."""
    invalid = Greater(b, a) if allow_equal else GreaterEqual(b, a)
    relation = ">=" if allow_equal else ">"
    return ErrorIf(invalid, message or f"{a} must be {relation} {b}.",
                   paths=(b, a))
