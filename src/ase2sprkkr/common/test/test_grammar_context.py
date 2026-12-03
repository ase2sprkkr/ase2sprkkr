from concurrent.futures import ThreadPoolExecutor
from threading import Event

import pyparsing as pp
import pytest

from ..grammar import generate_grammar, GrammarPool


def parser_defaults():
    return pp.ParserElement.DEFAULT_WHITE_CHARS, pp.Keyword.DEFAULT_KEYWORD_CHARS


def test_nested_grammar_context_restores_defaults_after_exception():
    original = parser_defaults()
    with pytest.raises(ValueError, match="grammar failed"), generate_grammar():
        active = parser_defaults()
        assert active[0] == " \t\r"
        assert "-" in active[1]
        with generate_grammar():
            assert parser_defaults() == active
        assert parser_defaults() == active
        raise ValueError("grammar failed")
    assert parser_defaults() == original


def test_overlapping_grammar_contexts_restore_only_after_last_exit():
    original = parser_defaults()
    first_entered, second_entered, first_exited = Event(), Event(), Event()

    def first():
        with generate_grammar():
            first_entered.set()
            assert second_entered.wait(5)
        first_exited.set()

    def second():
        assert first_entered.wait(5)
        with generate_grammar():
            second_entered.set()
            assert first_exited.wait(5)
            # Construction still sees SPRKKR defaults after the first exit.
            assert "\n" not in pp.Word("x").whiteChars
            assert "-" in pp.Keyword("x").identChars

    with ThreadPoolExecutor(max_workers=2) as workers:
        futures = [workers.submit(first), workers.submit(second)]
        for future in futures:
            future.result(timeout=15)
    assert parser_defaults() == original


def test_grammar_pool_reuses_and_resets_parsers(tmp_path):
    from ..grammar import dependent_forward

    original = parser_defaults()
    built = []

    def factory():
        assert parser_defaults()[0] == " \t\r"
        forward = dependent_forward()
        def set_value(tokens):
            forward << pp.Literal(tokens[0])
        grammar = pp.Optional((pp.Word(pp.nums) + ":").set_parse_action(set_value)) + forward
        built.append(grammar)
        return grammar

    pool = GrammarPool(factory)
    def check(value):
        assert pool.parse_string(f"{value}:{value}\n", parse_all=True).as_list() == [value, ":", value]

    check("1")
    # Neither a successful nor a failed parse may supply a missing dependency.
    for source in ("1", "2:3", "2"):
        with pytest.raises(pp.ParseBaseException):
            pool.parse_string(source, parse_all=True)
    check("3")
    assert len(built) == 1 and parser_defaults() == original
    file = tmp_path / "input"
    file.write_text("4:4\n")
    with generate_grammar():
        check("4")
        assert pool.parse_file(file, parse_all=True).as_list() == ["4", ":", "4"]
        assert pool.parse_string("4:4 y").as_list() == ["4", ":", "4"]
        with pytest.raises(pp.ParseBaseException):
            pool.parse_string("4:4 y", parse_all=True)
    check("5")
    assert parser_defaults() == original
    with pool.acquire() as first, pool.acquire() as second:
        assert first is not second
    for _ in range(3):
        with ThreadPoolExecutor(max_workers=1) as workers:
            workers.submit(check, "789").result(timeout=5)
    assert len(built) == 2


def test_pooled_parse_survives_restored_defaults_when_another_builder_exits():
    original = parser_defaults()
    builder_entered, parsing, builder_exited = Event(), Event(), Event()

    def build():
        with generate_grammar():
            builder_entered.set()
            assert parsing.wait(5)
        builder_exited.set()

    def factory():
        def check_during_parse():
            assert builder_entered.is_set()
            parsing.set()
            assert builder_exited.wait(5)
            assert parser_defaults() == original
        return pp.Literal("x").set_parse_action(check_during_parse)

    pool = GrammarPool(factory)
    with ThreadPoolExecutor(max_workers=2) as workers:
        builder = workers.submit(build)
        assert builder_entered.wait(5)
        parser = workers.submit(pool.parse_string, "x\n", True)
        assert parser.result(timeout=15).as_list() == ["x"]
        builder.result(timeout=15)
    assert parser_defaults() == original

@pytest.mark.parametrize("wrapper_name", ("Forward", "Suppress", "TokenConverter"))
def test_lightweight_wrappers_ignore_comments_without_skipping_whitespace(wrapper_name):
    from .. import grammar as light

    with generate_grammar():
        wrapper = getattr(light, wrapper_name)(pp.Literal("B").leave_whitespace())
        parser = pp.Literal("A") + wrapper
        parser.ignore("#" + pp.rest_of_line + pp.LineEnd())
    assert parser.parse_string("A# comment\nB", parse_all=True)[0] == "A"
    with pytest.raises(pp.ParseBaseException):
        parser.parse_string("A\nB", parse_all=True)


def test_forward_propagates_ignored_comments_to_new_targets():
    from ..grammar import Forward

    with generate_grammar():
        forward = Forward(pp.Empty())
        first = pp.Literal("B") + "=" + pp.Word(pp.nums)
        second = pp.Literal("C") + "=" + pp.Word(pp.nums)
        parser = pp.Literal("A") + forward
        parser.ignore("#" + pp.rest_of_line + pp.LineEnd())

    for _ in range(5):
        for target, name in ((first, "B"), (second, "C")):
            forward << target
            assert parser.parse_string(
                f"A # comment\n{name} # comment\n=1", parse_all=True
            ).as_list() == ["A", name, "=", "1"]


def test_comment_grammar_does_not_change_native_table_or_shared_tokens():
    from ..grammar import line_end
    from ..grammar_types import Table, integer

    from ...potentials.definitions.potential import potential_definition

    # FULLPOT coefficients are an unnamed repeated section using line_end.
    # Compiling the potential parser must not mutate that shared delimiter.
    with potential_definition.grammar().acquire():
        assert not line_end.ignoreExprs

    table = Table([int], header=False)

    # Build a comment-aware table first. Its ignore rule must not leak into
    # a subsequently compiled native table or the shared newline template.
    def commented():
        return table.grammar().ignore(pp.Regex(r"(?:\n[ \t\r]*)*#[^\n]*"))

    comment_pool = GrammarPool(commented)
    comment_pool.parse_string("1\n# comment\n2", parse_all=True)

    def native():
        return table.grammar() + line_end + pp.Literal("#DATASET")

    native_pool = GrammarPool(native)
    assert native_pool.parse_string("1\n#DATASET", parse_all=True)[-1] == "#DATASET"
    assert not line_end.ignoreExprs

    # Static grammar-type syntax is shared independently of Table.
    GrammarPool(lambda: integer.grammar().ignore("#" + pp.restOfLine + pp.LineEnd())).parse_string("# comment\n1", parse_all=True)
    assert not integer._grammar.ignoreExprs
