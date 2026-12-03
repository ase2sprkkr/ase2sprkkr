import pytest

from ..debug import backtrace_pyparsing, check_whitespaces


class GrammarNode:
    def __init__(self, *, expr=None, exprs=None, white_chars=None):
        if expr is not None:
            self.expr = expr
        if exprs is not None:
            self.exprs = exprs
        self.whiteChars = frozenset({"\t", " ", "\r"}) if white_chars is None else white_chars


def test_nested_and_recursive_grammar():
    leaf = GrammarNode()
    branch = GrammarNode(expr=leaf)
    root = GrammarNode(exprs=[branch])
    visited = []
    backtrace_pyparsing(root, visited.append)
    assert visited == [root, branch, leaf]
    check_whitespaces(root)
    leaf.whiteChars = {" "}
    with pytest.raises(ValueError, match="Bad white chars"):
        check_whitespaces(root)

    leaf.expr = root
    visited.clear()
    backtrace_pyparsing(root, visited.append)
    assert visited == [root, branch, leaf]
