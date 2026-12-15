import io
import re
import warnings
import pickle
from types import MappingProxyType

import numpy as np
import pyparsing as pp
import pytest

from ...common import grammar_types as gt
from ...common.configuration_definitions import NotAllowed, case, gather, if_defined, switch
from ...common.configuration_transaction import ConfigurationTransaction, PostChangeHookError
from ...common.generated_configuration_definitions import GeneratedValueDefinition, Length
from ...common.native_preset_io import preset_read_context
from ...common.options import DangerousValue
from ...common.value_definitions import ValueDefinition
from ...common.warnings import DataValidityError, DataValidityWarning
from .. import input_parameters_definitions as cd
from ._pytest_helpers import assert_equal, assert_not_valid, assert_parse

V = cd.InputValueDefinition


def compact(value):
    return re.sub(r"\s+", " ", value).strip()


def _generated_one(section):
    return 1


@pytest.mark.parametrize("explicit_native_alias", (False, True))
def test_written_name_is_only_a_native_name(explicit_native_alias):
    names = ("INTERNAL", "ALIAS", "NATIVE") if explicit_native_alias else ("INTERNAL", "ALIAS")
    schema = cd.InputParametersDefinition.definition_from_dict({"ENERGY": [V(names, int, written_name="NATIVE")]})
    for name in ("INTERNAL", "ALIAS", "NATIVE"):
        section = schema.read_from_string(f"ENERGY {name}=7").ENERGY
        assert section["INTERNAL"]() == 7 and "NATIVE=7" in section.to_string()
    assert section.get_member("ALIAS") is section.ALIAS is section["INTERNAL"]
    for reserved in ("ALIAS", "native"):
        with pytest.raises(TypeError):
            section.add(reserved, 8)
    if explicit_native_alias:
        assert section.get_member("NATIVE") is section.NATIVE is section["INTERNAL"]
    else:
        with pytest.raises(KeyError):
            section.get_member("NATIVE", unknown=None)
        with pytest.raises(AttributeError):
            section.NATIVE


@pytest.mark.parametrize("ordered", (False, True))
def test_gather(ordered):
    def optional(item):
        return item._parent.C() == 3

    schema = _switch_schema([
        *gather(V("A", int, is_optional=optional), V("B", int, is_optional=optional)),
        V("C", 3),
    ], ordered=ordered)
    section = schema.read_from_string("ENERGY C=3").ENERGY
    assert compact(section.to_string()) == "ENERGY C=3"
    section.C = 4
    with pytest.raises(NotImplementedError):
        section.to_string(validate=False)
    section.C = 3
    section.A = 1
    with pytest.raises(NotImplementedError):
        section.to_string(validate=False)
    section.B = 2
    native = "ENERGY A B=1 2 C=3"
    assert compact(section.to_string()) == native
    assert schema.read_from_string(native).ENERGY.to_dict() == {"A": 1, "B": 2, "C": 3}


def test_numpy_array():
    data = """ENERGY A=3 B=2
    1 1
    2 2
    3 3
    4 5 6
    5 9 8
    E=77"""
    expected = {"ENERGY": {
        "A": 3, "B": 2, "C": np.array([[1., 1], [2, 2], [3, 3]]),
        "D": np.array([[4., 5, 6], [5, 9, 8]]), "E": 77,
    }}
    for lines_c, lines_d, force_order in ((3, 2, False), (3, 2, True), ("A", lambda B: int(B), False)):
        definition = cd.InputParametersDefinition.definition_from_dict({"ENERGY": [
            V("A", 1), V("B", 2),
            V("C", gt.NumpyArray(lines=lines_c), name_in_grammar=False),
            V("D", gt.NumpyArray(lines=lines_d), name_in_grammar=False), V("E", 3),
        ]})
        definition["ENERGY"].force_order = force_order
        assert_parse(data, expected, definition.grammar())

    def check(array_type, value, expected_text):
        assert array_type.string(value) == expected_text
        with generate_grammar_context():
            assert_equal(np.asarray(value), array_type.parse(expected_text))

    for indentation, expected in ((0, " 1  2  3\n 4  5  6"), (2, "   1  2  3\n   4  5  6")):
        check(gt.NumpyArray(indented=indentation, item_format="%2.0f"), [[1, 2, 3], [4, 5, 6]], expected)
    check(gt.NumpyArray(shape=(5,), items_per_line=3, item_format="%2d", written_delimiter="", dtype=int),
          [1, 2, 3, 4, 5], " 1 2 3\n 4 5")
    values = [[1, 2, 3, 4, 5, 6], [4, 5, 6, 7, 8, 9]]
    for kwargs in ({}, {"no_newline_at_end": False}):
        check(gt.NumpyArray(indented=(8, 2), item_format="%2.0f", **kwargs), values,
              " 1  2  3\n    4  5\n    6\n 4  5  6\n    7  8\n    9" + ("\n" if kwargs else ""))
    check(gt.NumpyArray(line_length=8, item_format="%2.0f", shape=(2, -1)), values,
          " 1  2  3\n 4  5  6\n 4  5  6\n 7  8  9")


def generate_grammar_context():
    from ...common.grammar import generate_grammar

    return generate_grammar()


@pytest.mark.parametrize("remove_replaced", (False, True))
def test_copy_with_replaced_and_removed_members(remove_replaced):
    section = cd.InputSectionDefinition("CONTROL", [
        V("KEPT", 1, experimental=True), V("REPLACED", 2), V("LAST", 3), V("REMOVED", 4),
    ], experimental=True)
    removed = ["REMOVED", "REPLACED"] if remove_replaced else ["REMOVED"]
    new = V("NEW", 6)
    replacement = V("REPLACED", 5)
    copied = section.copy(add=[replacement, new], remove=removed,
                          defaults={"LAST": 8}, modify={"LAST": {"default_value": 9}})
    assert copied["NEW"] is new and copied["REPLACED"] is replacement
    assert copied["LAST"].default_value == 9 and section["LAST"].default_value == 3
    expected = ["KEPT", "LAST", "REPLACED", "NEW"] if remove_replaced else ["KEPT", "REPLACED", "LAST", "NEW"]
    assert list(copied.names()) == expected and copied["REPLACED"].default_value == 5
    assert copied.experimental and copied["KEPT"].experimental
    copied["KEPT"].default_value = 7
    assert section["KEPT"].default_value == 1
    assert list(section.names()) == ["KEPT", "REPLACED", "LAST", "REMOVED"]
    with pytest.raises(KeyError):
        section.copy(remove=["MISSING"])
    with pytest.raises(KeyError, match="REPLACED"):
        section.copy(add=[replacement], defaults={"REPLACED": 8})
    with pytest.raises(ValueError, match="Cannot rename"):
        section.copy(modify={"KEPT": {"name": "LAST"}})


def test_shared_simple_value_definition():
    member = V("VALUE", 1)
    first = cd.InputParametersDefinition("first", [
        cd.InputSectionDefinition("MAIN", [member]),
    ])
    second = cd.InputParametersDefinition("second", [
        cd.InputSectionDefinition("OTHER", [member]),
    ])
    assert first.read_from_string("MAIN VALUE=2").MAIN.VALUE() == 2
    assert second.read_from_string("OTHER VALUE=3").OTHER.VALUE() == 3


def test_definition_copy_keeps_declarative_behavior():
    from ..input_parameters import InputParameters

    bsf = InputParameters.definition("BSF")
    assert bsf.copy()["TASK"]["KPATH"].choices_for_atoms is bsf["TASK"]["KPATH"].choices_for_atoms
    band = InputParameters.definition("BAND")
    assert band.copy(name="preset").accepted_task_selectors() == ("BAND",)


def test_copy_rederives_type_and_expert_defaults():
    value = V("A", int)
    table = gt.Table([int])
    assert not value.copy(type=table).name_in_grammar
    assert value.copy(type=table, name_in_grammar=True).name_in_grammar
    assert not value.copy(is_expert=True).is_always_added
    assert V("A", int, is_always_added=True).copy(is_expert=True).is_always_added
    renamed = value.copy(name="B")
    assert renamed.written_name == renamed.structural_name == "B"
    named = V(("PUBLIC", "OLD"), int, structural_name="A")
    copied = named.copy(structural_name="B")
    assert copied.name == copied.written_name == "PUBLIC"
    assert copied.all_names == ("B", "PUBLIC", "OLD")
    renamed = named.copy(name="NEW")
    assert (renamed.structural_name, renamed.written_name) == ("A", "NEW")
    assert V("A", int, structural_name="A").copy(name="B").structural_name == "B"
    assert V("A", int, written_name="NATIVE").copy(name="B").written_name == "NATIVE"

    class SpecializedValue(V):
        def __init__(self, name, *, tag=None):
            super().__init__(name, int)
            self._tag = tag

    assert SpecializedValue("A", tag="metadata").copy()._tag == "metadata"


def test_modified_definition_copy_preserves_modifier():
    section = cd.InputSectionDefinition("MAIN", [
        V("N", Length("A")), V("A", gt.Array(int)),
    ])
    copied = section.copy(modify={"N": {"type": gt.Integer(min=1)}})
    root = cd.InputParametersDefinition("length", [copied]).create_object()
    root.MAIN.A = [1, 2]
    assert root.MAIN.N() == 2
    with pytest.raises(TypeError, match="modifier"):
        section["N"].copy(type=Length("A"))


def test_customized_spectroscopy_definitions_are_independent():
    from ..definitions import arpes, aipes

    first = aipes.definition()
    same = aipes.definition()
    other = arpes.definition()
    first["ENERGY"]["NE"].default_value = [10]
    for definition in (same, other):
        assert np.array_equal(definition["ENERGY"]["NE"].default_value, [300])
    assert first.create_object().ENERGY.EMAXEV() == 0.
    assert other.create_object().ENERGY.EMAXEV() == 5.


def test_spec_angular_scan():
    from ..input_parameters import InputParameters

    p = InputParameters.create("ARPES")
    el = p.SPEC_EL
    el.THETA = [0., 10.]
    with pytest.raises(DataValidityError, match="nonzero THETA range requires NT >= 2"):
        el.validate()
    el.NT = 2
    el.validate()
    el.NP = 2
    with pytest.raises(DataValidityError, match="NP > 1 requires a nonzero PHI range"):
        el.validate()
    el.set(BETA2=30., ROTAXIS=[0., 1., 0.])
    with pytest.raises(DataValidityError, match="NP > 1 requires a nonzero PHI range"):
        el.validate()
    el.set(BETA1=-30., BETA2=None, ROTAXIS=None)
    with pytest.warns(DataValidityWarning, match="BETA1 alone does not activate"):
        el.validate()
    el.BETA2 = 30.
    with pytest.raises(DataValidityError, match="ROTAXIS"):
        el.validate()
    el.ROTAXIS = [0., 1., 0.]
    el.validate()


def test_spec_momentum_scan():
    from ..input_parameters import InputParameters

    p = InputParameters.create("ARPES")
    definition = p._definition
    p.CONTROL.POTFIL = "Fe.pot"
    el = p.SPEC_EL
    el.set(K1=[1., 0.], NK1=2, K2=[0., 1.], NK2=2)
    assert not el["THETA"].is_allowed()
    text = p.to_string(validate=True)
    parsed = definition.read_from_string(text)
    np.testing.assert_equal(parsed.to_dict(), p.to_dict())
    for name in ("NK1", "NK2"):
        missing = re.sub(rf"(?m)^\s*{name}=.*\n", "\n", text)
        with pytest.raises(pp.ParseBaseException, match=rf"Missing non-optional input item SPEC_EL\.{name}"):
            definition.read_from_string(missing)
    p.TASK.INPVER = 0
    assert not el["NK1"].is_allowed()
    p.TASK.INPVER = 1
    assert el.NK1() == 2
    el.K1 = None
    assert el.THETA.is_allowed() and not el["NK1"].is_allowed()


def test_length_reports_all_mismatches_once():
    definition = cd.InputParametersDefinition.definition_from_dict({"ENERGY": [
        V("N", Length("A_internal", "B", "C")),
        V("A", gt.Array(int), structural_name="A_internal", is_optional=True),
        *(V(name, gt.Array(int), is_optional=True) for name in ("B", "C")),
    ]})
    section = definition.create_object().ENERGY
    message = "Lengths differ: A=1, B=2, C=3"
    with pytest.warns(DataValidityWarning, match=message) as issues:
        section.set(A=[1], B=[1, 2], C=[1, 2, 3])
    assert len(issues) == 1
    with pytest.raises(DataValidityError, match=message):
        section.validate("save")
    with pytest.warns(DataValidityError, match="Lengths differ from N=2: A=1, B=2, C=3") as issues:
        invalid = definition.read_from_string("ENERGY N=2 A=1 B=1 2 C=1 2 3")
    assert len(issues) == 1
    with pytest.raises(DataValidityError, match=message):
        invalid.to_string(validate="save")


def test_length():
    definition = cd.InputParametersDefinition.definition_from_dict({"ENERGY": [
        V("A", 1),
        V("NK", Length("K1", "K2", type=gt.Integer(max=3))),
        V("K1", gt.Array(int), is_optional=True), V("K2", gt.Array(int), is_optional=True),
        V("NOT_STORED", int, is_stored=False, is_optional=False, is_required=False),
        GeneratedValueDefinition("GENERATED", _generated_one),
    ]})
    parameters = pickle.loads(pickle.dumps(definition.copy())).create_object()
    section = parameters.ENERGY
    section.set(K1=[1, 2, 3], K2=[2, 2, 3])
    assert section.NK() == 3
    assert compact(parameters.to_string()) == "ENERGY A=1 NK=3 K1=1 2 3 K2=2 2 3"
    with pytest.raises(DataValidityError):
        section.NK = 7
    with pytest.raises(DataValidityError) as error:
        section.set(K1=[1]*4, K2=[2]*4)
    assert error.value.paths == (("ENERGY", "NK"),) and section.NK() == 3
    for name, length in (("K1", 3), ("K2", None)):
        section[name].set_dangerous("invalid")
        assert section.NK() == length
    section.set(K1=[1, 2, 3], K2=[2, 2, 3])
    parsed = definition.read_from_string(parameters.to_string(), report_invalid="raise")
    with pytest.warns(DataValidityError, match="less than or equal to 3") as issues:
        invalid_length = definition.read_from_string("ENERGY A=1 NK=4 K1=1 1 1 1 K2=2 2 2 2")
    assert [issue.message.paths for issue in issues] == [(("ENERGY", "NK"),)]
    assert invalid_length.ENERGY.NK() == 4

    for sources in ("K1=1 2 3", "K2=2 2 3"):
        with pytest.raises(pp.ParseBaseException, match="Missing non-optional input item ENERGY.NK"):
            definition.read_from_string(f"ENERGY A=1 {sources}")

    absent = definition.read_from_string("ENERGY A=1", report_invalid="raise")
    assert absent.ENERGY.NK() is None and "NK=" not in absent.to_string(validate=True)

    with pytest.warns(DataValidityWarning, match="Lengths"):
        parsed.ENERGY.K2 = [2, 2]
    assert_equal(parsed.ENERGY.K2(), [2, 2])
    with pytest.warns(DataValidityWarning, match="Lengths"):
        parsed.validate("setup")
    with pytest.raises(DataValidityError, match="Lengths"):
        parsed.to_string(validate="save")
    parsed.ENERGY.K1 = [1, 2]
    assert parsed.ENERGY.NK() == 2
    parsed.to_string(validate="save")

    definition = cd.InputParametersDefinition.definition_from_dict({"ENERGY": [
        V("A", 1), V("NK", Length("K1", "K2", "K3", resizable=True, type=gt.Integer(min=0, max=5))),
        V("K1", gt.Array(int), is_optional=True, item_default=1),
        V("K2", gt.NumpyArray(int), name_in_grammar=True, is_optional=True, item_default=2),
        V("K3", gt.Array(int, length=3), is_repeated="REPEATED", is_optional=True, item_default=[1, 2, 3]),
    ]})
    restored = pickle.loads(pickle.dumps(definition.copy()))
    section = restored.create_object().ENERGY
    section.K3[2] = [4, 5, 6]
    section.K2._definition.item_default = None
    with pytest.raises(DataValidityError, match="Invalid resize length"):
        section.K3[5] = [1, 2, 3]
    with pytest.warns(DataValidityError, match="item_default"):
        section.NK.set(4, retain_invalid="all", report_invalid="warn")
    with pytest.raises(DataValidityError, match="item_default"):
        section.K3[3] = [4, 5, 6]
    section.K2._definition.item_default = 2
    for name, expected in (("K1", [1]*3), ("K2", [2]*3), ("K3", [[1, 2, 3]]*2 + [[4, 5, 6]])):
        np.testing.assert_equal(section[name](), expected)
    section.NK = 2
    section.K3[1] = [3, 3, 3]
    section.NK = 5
    np.testing.assert_array_equal(section.K3(), [[1, 2, 3], [3, 3, 3]] + [[1, 2, 3]] * 3)
    section.NK = 2
    for invalid in (-1, DangerousValue(3)):
        with pytest.raises(DataValidityError):
            section.NK = invalid
    assert section.NK() == 2
    section.NK = 0
    assert all(section[name]() is None for name in ("NK", "K1", "K2", "K3"))
    section.NK = 2

    # Reset restores defaults, not necessarily zero elements.
    for name, value in (("K1", [1]), ("K2", [2]), ("K3", [1, 2, 3])):
        section[name]._definition.default_value = section[name]._definition.type.convert(value)
    section.NK = None
    assert section.NK() == 1
    section.NK = 2

    old_values = {name: section[name]().copy() for name in ("K1", "K2", "K3")}
    def reject_growth(root, _why):
        if len(root["ENERGY"]["K1"]()) > 2:
            return DataValidityError("generated setter produced too many values")

    restored.validators = (reject_growth,)
    with pytest.raises(DataValidityError):
        section.NK = 3
    for name, old in old_values.items():
        np.testing.assert_array_equal(section[name](), old)

    restored.validators = ()
    section.K2.set(DangerousValue(17, validate=False))
    with pytest.warns(DataValidityError, match="whole option"):
        section.NK.set(3, report_invalid="warn")
    assert section.NK() == 2 and section.K2() == 17
    for name in ("K1", "K3"):
        np.testing.assert_equal(section[name](), old_values[name])


def test_sparse_length_presence():
    section = cd.InputParametersDefinition.definition_from_dict({"ENERGY": [
        V("N", Length("A")), V("A", int, is_repeated="DICT", is_optional=True),
    ]}).create_object().ENERGY
    section.A[2] = 7
    assert section.N() == 1 and "N=1" in section.to_string()


def test_standard_container_access_during_transactions():
    root = cd.InputParametersDefinition([
        cd.InputSectionDefinition("OUTER", [cd.InputSectionDefinition("CONTROL", [V("VALUE", 1)])])
    ]).create_object()
    with ConfigurationTransaction(root) as transaction:
        section = root["OUTER"]["CONTROL"]
        assert section.VALUE() == 1
        with transaction.savepoint() as savepoint:
            section.add("EXTRA", DangerousValue("unchecked"))
            assert "EXTRA" in section and section["EXTRA"].is_dangerous()
            savepoint.rollback()
        assert "EXTRA" not in section


def test_option_result_state_survives_rollback_and_pickle():
    definition = cd.InputParametersDefinition.definition_from_dict(
        {"CONTROL": [V("VALUE", 1, result_is_visible=True)]}
    )
    section = definition.copy().create_object().CONTROL
    option = section.VALUE
    assert option.result == option.default_value == 1
    option.result = None
    for expected in (None, 1):
        assert option.result == option.default_value == expected
        with ConfigurationTransaction(section) as transaction, transaction.savepoint() as savepoint:
            option.set(2)
            assert option.result == 2
            savepoint.rollback()
        assert option.result == expected
        option.clear_result()
    assert pickle.loads(pickle.dumps(option)).result == 1
    option.result = 4
    option.set(5)
    assert option.result == 5 and option.default_value == 1


def test_parse_validation_uses_parsed_input(tmp_path):
    seen = []

    def parsed_keywords(section, why):
        if why == "parse":
            parsed = ConfigurationTransaction.parsed_values(section)
            seen.append(None if parsed is None else parsed["MODE"])
            if section.MODE() == 7:
                raise RuntimeError("parsed value rejected")

    definition = cd.InputParametersDefinition(
        [cd.InputSectionDefinition("CONTROL", [V("MODE", 1)], validators=parsed_keywords)]
    )
    parameters = definition.create_object()
    section = parameters.CONTROL
    section.set(validation_reason="parse", MODE=2)
    assert section.MODE() == 2 and seen == [None]

    values = definition.parse("CONTROL MODE=5")
    with ConfigurationTransaction.use(parameters, why="parse") as transaction:
        parameters.set(values)
        section.set(MODE=6)
        with transaction.savepoint() as savepoint:
            section.clear()
            savepoint.rollback()
    assert section.MODE() == 6 and seen[-1] == 5

    with pytest.raises(RuntimeError, match="parsed value rejected"):
        parameters.read_from_file(io.StringIO("CONTROL\n\tMODE=7\n"))
    assert section.MODE() == 6

    source = tmp_path / "source.inp"
    source.write_text("CONTROL MODE=8")
    with pytest.raises(RuntimeError, match="rollback"):
        with ConfigurationTransaction(parameters, why="parse"):
            parameters.read_from_file(source)
            assert parameters.original_filename == str(source)
            raise RuntimeError("rollback")
    assert section.MODE() == 6 and parameters.original_filename is None


def test_section_assignment_accepts_read_only_mappings_and_preserves_input():
    definition = cd.InputParametersDefinition([
        cd.InputSectionDefinition("CONTROL", [V("MODE", 1)]),
        cd.InputSectionDefinition("REPEATED", [V("MODE", 1)], is_repeated=True),
    ])
    parameters = definition.create_object()
    values = {"MODE": 2}
    readonly = MappingProxyType(values)
    parameters.set({"CONTROL": readonly})
    assert parameters.CONTROL.MODE() == 2

    parameters.CONTROL.set(readonly, MODE=3)
    assert parameters.CONTROL.MODE() == 3
    assert values == {"MODE": 2}

    parameters.REPEATED.set(MappingProxyType({0: readonly}))
    assert parameters.REPEATED[0].MODE() == 2

    with pytest.raises(ValueError, match="Only a mapping"):
        parameters.CONTROL.set([("MODE", 5)])
    assert parameters.CONTROL.MODE() == 3


def test_dangerous_values_without_native_mixed_grammar():
    definition = ValueDefinition("VALUE", int)
    option = definition.create_object()
    for value, expected in ((DangerousValue("not an integer"), "not an integer"),
                            ("invalid integer", "invalid integer")):
        option.set(value, retain_invalid="all", report_invalid="ignore")
        assert option.is_dangerous() and option() == expected
        output = io.StringIO()
        definition.write_value(output, option, option(unpack=False))
        assert output.getvalue() == f'"{expected}"'


@pytest.mark.parametrize("text", [
    "TASK BSF KA=invalid HFF EXTRA=invalid TITLE=A=B UNKNOWN",
    "TASK HFF KA = invalid EXTRA=invalid TITLE=A=B UNKNOWN BSF",
])
def test_dangerous_parsing_preserves_item_identity(text):
    definition = cd.InputParametersDefinition.definition_from_dict({"TASK": [
        V("TASK", gt.Keyword("BSF"), name_in_grammar=False),
        V("HFF", False),
        V("KA", gt.SetOf(float, length=3)),
        V("TITLE", gt.QString.I),
    ]})
    values = definition.parse(text, allow_dangerous=True)["TASK"]
    invalid = values.pop("KA")
    assert isinstance(invalid, DangerousValue) and invalid.value == "invalid"
    assert values == {
        "TASK": "BSF", "HFF": True, "EXTRA": "invalid",
        "TITLE": "A=B", "UNKNOWN": True,
    }


@pytest.mark.parametrize("force_order", (False, True))
def test_grammar_changes_and_pickle(force_order):
    definition = _switch_schema([V("REQUIRED", int, is_optional=True), V("MODE", 1)],
                                ordered=force_order, name="CONTROL")
    section = definition["CONTROL"]
    source = "CONTROL MODE=2"
    assert definition.parse(source).to_dict() == {"CONTROL": {"MODE": 2}}
    hits = []

    def record(grammar):
        grammar.add_parse_action(lambda *_args: hits.append(True))

    section["MODE"].add_grammar_hook(record)
    definition.parse(source)
    assert hits
    section["MODE"].remove_grammar_hook(record)
    hits.clear()
    definition.parse(source)
    assert not hits
    assert pickle.loads(pickle.dumps(definition)).parse(source).to_dict() == {"CONTROL": {"MODE": 2}}

    section["REQUIRED"].is_optional = False
    definition.clear_grammar_cache()
    with pytest.raises(pp.ParseBaseException):
        definition.parse(source)
    with pytest.warns(DataValidityError, match="CONTROL.REQUIRED"):
        assert definition.read_from_string(source, allow_incomplete=True).CONTROL.MODE() == 2
    with pytest.raises(pp.ParseBaseException):
        definition.parse(source)
    assert definition.read_from_string("CONTROL REQUIRED=2 MODE=3").CONTROL.REQUIRED() == 2


def test_incomplete_parse_policy_survives_delayed_and_nested_validation():
    definition = cd.InputParametersDefinition.definition_from_dict(
        {"CONTROL": [V("REQUIRED", int, is_optional=lambda _option: False), V("MODE", 1)]}
    )
    values = definition.parse("CONTROL MODE=2", allow_incomplete=True)
    parameters = definition.create_object()

    # The parsed policy must survive delayed assignment, including keyword overrides.
    with pytest.warns(DataValidityError, match="CONTROL.REQUIRED"):
        parameters.CONTROL.set(values["CONTROL"], MODE=3, validation_reason="parse")
    assert parameters.CONTROL.MODE() == 3

    with preset_read_context():
        fragment = definition.parse("CONTROL MODE=4", allow_incomplete=True)
    with warnings.catch_warnings():
        warnings.simplefilter("error", DataValidityError)
        parameters.set(fragment)
    assert parameters.CONTROL.MODE() == 4

    strict = definition.create_object()
    validated = []

    def validate_nested(_section, why):
        if why == "parse":
            with pytest.raises(pp.ParseBaseException, match="CONTROL.REQUIRED"):
                strict.read_from_file(io.StringIO("CONTROL MODE=9"))
            validated.append(True)

    outer_definition = cd.InputParametersDefinition(
        [cd.InputSectionDefinition(
            "CONTROL", [V("REQUIRED", int, is_optional=False, is_required=False), V("MODE", 1)],
            validators=validate_nested,
        )]
    )
    with pytest.warns(DataValidityError, match="CONTROL.REQUIRED") as issues:
        outer = outer_definition.read_from_string("CONTROL MODE=2", allow_incomplete=True)
    assert len(issues) == 1 and validated
    assert strict.CONTROL.MODE() == 1 and outer.CONTROL.MODE() == 2


@pytest.mark.parametrize("cross_section", [False, True])
def test_conditional_length(cross_section):
    def mode_is_one(option):
        section = option._parent
        source = section._root["SECTION_B"] if cross_section else section
        return source["MODE"]() == 1

    members = [
        V("OTHER", 1),
        V("VALUES", gt.Array(int), is_optional=True),
        V("NVALUES", Length("VALUES"), condition=mode_is_one),
    ]
    name = "SECTION_A" if cross_section else "CONTROL"
    sections = {name: members}
    if cross_section:
        sections["SECTION_B"] = [V("MODE", 1)]
    else:
        members.append(V("MODE", 1))
    definition = cd.InputParametersDefinition.definition_from_dict(sections)

    def read(values, mode, **kwargs):
        selector = f"\nSECTION_B MODE={mode}" if cross_section else f" MODE={mode}"
        return definition.read_from_string(f"{name} OTHER=1 {values}{selector}", **kwargs)[name]

    assert "NVALUES=3" in read("VALUES=1 2 3 NVALUES=3", 1).to_string()
    with pytest.warns(DataValidityError):
        read("VALUES=1 2 3 NVALUES=2", 1)
    with pytest.raises(pp.ParseBaseException):
        read("VALUES=1 2 3 NVALUES=3", 2)
    with pytest.raises(pp.ParseBaseException, match="Missing non-optional input item"):
        read("VALUES=1 2 3", 1)
    with pytest.warns(DataValidityError, match=f"Missing non-optional input item {name}.NVALUES"):
        assert read("VALUES=1 2 3", 1, allow_incomplete=True).NVALUES() == 3
    assert read("", 1, report_invalid="raise")["NVALUES"]() is None
    assert "NVALUES=" not in read("VALUES=1 2 3", 2).to_string(validate=True)

    if cross_section:
        with preset_read_context():
            assert read("VALUES=1 2 3", 1, allow_incomplete=True, report_invalid="raise").NVALUES() == 3
            with pytest.raises(DataValidityError, match="Lengths differ from NVALUES=2: VALUES=3"):
                read("VALUES=1 2 3 NVALUES=2", 1, allow_incomplete=True, report_invalid="raise")
            with pytest.raises(pp.ParseBaseException, match="not allowed"):
                read("VALUES=1 2 3 NVALUES=3", 2, allow_incomplete=True, report_invalid="raise")


@pytest.mark.parametrize("required", (True, False, "save"))
def test_local_condition_result(required):
    reason = NotAllowed("inactive here")
    active = False
    schema = _switch_schema([
        V("A", 1, condition=lambda item: active or reason,
          is_required=lambda item: required if active else pytest.fail("inactive requiredness"),
          is_optional=False),
    ])
    section = schema.create_object().ENERGY
    option = section["A"]
    assert option.is_allowed() is reason and not option.is_required()
    with pytest.raises(AttributeError, match="inactive here"):
        section.A
    active = True
    assert option.is_allowed() and option.is_required() == required


@pytest.mark.parametrize("repeated,kind", [
    (False, "condition"), (True, "switch"),
    (False, "section"), (True, "section"),
])
def test_explicit_state_preserves_inactive_members(repeated, kind):
    if kind == "section":
        members = [cd.InputSectionDefinition("ROW", [V("VALUE", int)], is_repeated=repeated)]
        values = {"ROW": [{"VALUE": 7}] if repeated else {"VALUE": 7}}
        repeated = False
    else:
        members = [V("VALUE", 5), V("SAME", 3), V("UNSET", 9)]
        values = {"VALUE": 7, "SAME": 3}
    if kind == "condition":
        for member in members:
            member.condition = lambda item: item._parent.MODE() == 1
    else:
        members = switch("MODE", {1: members, 2: []})
    root = _switch_schema([V("MODE", 2), *members], ordered=False, name="CONTROL",
                          is_repeated=repeated, is_expert=not repeated).create_object()

    def wrapped(data):
        return {"CONTROL": [data] if repeated else data}

    root.set(wrapped({"MODE": 1, **values}))
    section = root["CONTROL"][0] if repeated else root["CONTROL"]
    value = section[next(iter(values))]
    assert value.has_any_value(include_inactive=False) and value.is_changed(include_inactive=False)
    section.MODE = 2
    assert value.has_any_value() and value.is_changed()
    assert not value.has_any_value(include_inactive=False) and not value.is_changed(include_inactive=False)
    assert not section.is_changed(include_inactive=False)
    assert value.has_stored_value()
    if kind != "section":
        assert section["SAME"].has_stored_value() and not section["UNSET"].has_stored_value()
    explicit = wrapped({"MODE": 2, **values})
    assert root.as_dict(only_changed=False) == wrapped({"MODE": 2})
    for why in ("set", "setup", "save"):
        issues = root.validate(why, report_invalid="ignore")
        inactive = [issue for issue in issues if "is inactive and will not be saved" in str(issue)]
        assert len(inactive) == (len(values) if why in ("setup", "save") else 0)
        assert all(isinstance(issue, DataValidityWarning) and not isinstance(issue, DataValidityError)
                   for issue in inactive)
        direct = value.validate(why, report_invalid="ignore")
        assert len(direct) == (1 if why in ("setup", "save") else 0)
    before = root.to_string(validate=False)
    assert ("CONTROL" if not repeated else "VALUE=") not in before
    copied = root.copy(copy_values=True)
    assert root.as_dict(only_changed="explicit") == copied.as_dict(only_changed="explicit") == explicit
    root.clear_inactive()
    assert root.as_dict("stored") == wrapped({"MODE": 2})
    assert root.to_string(validate=False) == before
    (copied["CONTROL"][0] if repeated else copied["CONTROL"]).MODE = 1
    assert "VALUE=7" in copied.to_string(validate=False) and section.MODE() == 2


def test_clear_inactive_below_inactive_ancestor():
    section = _switch_schema([
        V("MODE", 1),
        cd.InputSectionDefinition("OUTER", [
            cd.InputSectionDefinition("INNER", [V("A", 1), V("B", 2)]),
            V("KEEP", 3),
        ], condition=lambda item: item._parent.MODE() == 1),
    ], ordered=False).create_object().ENERGY
    section.set({"OUTER": {"INNER": {"A": 7, "B": 8}, "KEEP": 9}})
    outer = section.OUTER
    inner = outer.INNER
    section.MODE = 2
    inner.A.clear_inactive()
    assert not inner.A.is_set() and inner.B() == 8
    inner.clear_inactive()
    assert not inner.B.is_set() and outer["KEEP"]() == 9
    section.MODE = 1
    assert inner.A() == 1 and inner.B() == 2


@pytest.mark.parametrize("fallback", (None, False))
def test_case_requires_true_fallback(fallback):
    with pytest.raises(ValueError, match="True fallback"):
        case({fallback: []})


@pytest.mark.parametrize("repeated", (False, True))
def test_find_section_by_public_and_structural_name(repeated):
    section = cd.InputSectionDefinition
    root = cd.InputParametersDefinition([section("OUTER", [V("MODE", 1), *switch("MODE", {
        1: section(("INNER", "ALIAS", "first"), [V("VALUE", 1)], structural_name="FIRST", is_repeated=repeated),
        2: section(("INNER", "ALIAS"), [V("VALUE", 2)], structural_name="SECOND", is_repeated=repeated),
    })])]).create_object()
    first, second = root.OUTER["FIRST"], root.OUTER["SECOND"]
    if repeated:
        first, second = first.add(), second.add()
    for mode, active, inactive in ((1, first, second), (2, second, first)):
        root.OUTER.MODE = mode
        for name in ("inner", "alias", active.structural_name, inactive.structural_name):
            expected = inactive if name == inactive.structural_name else active
            assert list(root.get_members(name, is_option=False)) == [expected]
        assert list(root.get_members("first", is_option=False, lower_case=False)) == (
            [first] if mode == 1 else []
        )


def test_repeated_section_condition_applies_to_occurrences():
    excluded = None

    def validator(row, why):
        if why == "setup" and row.VALUE() == 2:
            return DataValidityError("Invalid row", complete_only=True)

    schema = cd.InputParametersDefinition([cd.InputSectionDefinition(
        "ROWS", [V("VALUE", 1)], is_repeated=True, repeated_count=2,
        condition=lambda row: row.VALUE() != excluded, validators=validator,
    )])
    root = schema.create_object()
    diagnostics = root.ROWS.set([{"VALUE": 2}, {"VALUE": 3}], setup=True)
    assert any(str(issue) == "Invalid row" for issue in diagnostics)
    assert "VALUE=2" in root.to_string(validate=True)
    excluded = 2
    diagnostics = root.validate("setup", report_invalid="ignore")
    assert any("is inactive and will not be saved" in str(issue) for issue in diagnostics)
    assert any("exactly 2" in str(issue) for issue in diagnostics)
    assert root.as_dict(only_changed=False) == {"ROWS": [{}, {"VALUE": 3}]}
    native = root.to_string(validate=False)
    assert "VALUE=2" not in native and "VALUE=3" in native
    with pytest.warns(DataValidityWarning, match="is inactive and will not be saved"):
        with pytest.raises(DataValidityError, match="exactly 2"):
            root.to_string(validate=True)
    excluded = None
    with pytest.raises(DataValidityError, match="Invalid row"):
        root.validate("setup")

    root.ROWS.set([{}, {"VALUE": 3}])
    assert root.ROWS[0].as_dict("stored") == root.ROWS[0].as_dict("explicit") == {}
    assert root.ROWS.as_dict("stored") == [{}, {"VALUE": 3}]
    excluded = 1
    for why in ("setup", "save"):
        issues = root.validate(why, report_invalid="ignore")
        assert sum("is inactive and will not be saved" in str(issue) for issue in issues) == 1
        assert any("exactly 2" in str(issue) for issue in issues)


def _switch_schema(members, *, ordered=True, name="ENERGY", **kwargs):
    section = cd.InputSectionDefinition(name, members, force_order=ordered, **kwargs)
    section.custom_class = None
    schema = cd.InputParametersDefinition([section])
    schema.custom_class = None
    return schema


def _assert_speculative_parses(schema, source):
    with schema.grammar().acquire() as grammar:
        expected = grammar.parse_string(source, parse_all=True).as_list()
        for candidate in (grammar ^ pp.Literal("!"), (grammar + pp.Literal("!")) | grammar):
            assert_equal(candidate.parse_string(source, parse_all=True).as_list(), expected)


def test_switch():
    schema = _switch_schema([V("A", 1), *switch("A", {
        1: [V("B", 2), V("C", 1, is_optional=False)], 2: ["C", V("E", 1, is_expert=True), "B"],
    }, name="TEST_SWITCH")])
    assert "TEST_SWITCH" not in schema.description(verbose="all")
    assert "TEST_SWITCH" in schema.description(verbose="all", show_hidden=True)
    grammar = schema.grammar()
    for source in ("A=2 C=4 E=2 B=6", "A=1 B=5 C=5"):
        section = schema.read_from_string("ENERGY " + source).ENERGY
        assert compact(section.to_string()) == "ENERGY " + source
    for source in ("A=1 C=2 B=3", "A=1 B=5 C=5 B=6", "A=1 E=2 C=5", "A=1 B=2", "A=4"):
        assert_not_valid("ENERGY " + source, grammar)
    assert_parse("ENERGY A=1\n\tC=4", {"ENERGY": {"A": 1, "C": 4}}, grammar)
    with pytest.raises(DataValidityError, match="Unknown variant"):
        section["A"].set(4, retain_invalid="typed")
    section["A"].set(4, retain_invalid="typed", report_invalid="ignore")
    assert not section["B"].is_allowed()


def test_nested_switch_validates_only_active_structure():
    schema = _switch_schema([
        V("MODE", 2), V("SUBMODE", 9),
        *switch("MODE", {1: [*switch("SUBMODE", {1: V("B", 7)})], 2: []}),
    ], ordered=False)
    section = schema.create_object().ENERGY
    section.validate("setup")
    with pytest.raises(DataValidityError, match="Unknown variant"):
        section.MODE = 1
    assert section.MODE() == 2
    section.set(MODE=1, SUBMODE=1)
    assert section.B() == 7


def test_switch_native_names_and_shared_members():
    mode = gt.Keyword("ALIAS_MODE", "TEXT", "DECLARED", "INT", "EMPTY", aliases={"NATIVE_ALIAS": "ALIAS_MODE"})
    schema = _switch_schema([V("MODE", mode), *switch("MODE", {
        "ALIAS_MODE": "TEXT", "TEXT": ["A_text"],
        "DECLARED": V(("A_text", "ALIAS"), str, written_name="A"),
        "INT": V("A_int", int, written_name="A"), "EMPTY": [],
    })])
    section = schema.read_from_string("ENERGY MODE=NATIVE_ALIAS A=hello").ENERGY
    assert section.MODE() == "ALIAS_MODE" and section.A_text() == "hello"
    section.set({"MODE": "INT", "A_int": 42})
    with pytest.warns(DataValidityWarning, match=r"ENERGY\.A_text is inactive"):
        assert "A=42" in section.to_string()
    section.MODE = "DECLARED"
    assert section.ALIAS() == "hello"
    section.MODE = "EMPTY"
    with pytest.warns(DataValidityWarning, match=r"ENERGY\.A_(text|int) is inactive"):
        assert "A=" not in section.to_string()
    assert schema.copy().read_from_string("ENERGY MODE=INT A=7").ENERGY.A_int() == 7


@pytest.mark.parametrize("ordered", (False, True))
@pytest.mark.parametrize("kind", ("option", "section", "plain-section"))
def test_conditional_presence_and_structure(ordered, kind):
    def condition(item):
        return item._parent["MODE"]() == 1 or (NotAllowed("inactive") if kind == "option" else False)

    if kind == "option":
        member, raw, expected = V("B", int, is_optional=False, condition=condition), "B=7", 7
    else:
        member = cd.InputSectionDefinition("INNER", [V("X", int)], is_optional=False, condition=condition)
        member.custom_class = None
        raw, expected = "INNER X=7", {"X": 7}
    name = member.name
    structural = kind != "plain-section"
    members = switch("MODE", {1: member, 2: [], 3: [name]}) if structural else (member,)
    schema = _switch_schema([V("MODE", int), *members], ordered=ordered)
    source = f"ENERGY {raw} MODE=1" if not ordered and kind == "option" else f"ENERGY MODE=1 {raw}"
    assert schema.read_from_string(source).ENERGY.to_dict() == {"MODE": 1, name: expected}
    with pytest.raises(pp.ParseBaseException):
        schema.read_from_string("ENERGY MODE=1")
    assert schema.read_from_string("ENERGY MODE=2").ENERGY.to_dict() == {"MODE": 2}
    if structural:
        with pytest.raises(pp.ParseBaseException):
            schema.read_from_string(f"ENERGY MODE=2 {raw}", allow_incomplete=True)
    if kind == "option":
        supplied = schema.read_from_string("ENERGY MODE=3 B=7").ENERGY
        assert supplied.to_dict(only_changed="explicit") == {"MODE": 3, "B": 7}
        assert supplied.to_dict() == {"MODE": 3}


@pytest.mark.parametrize("selector_first", (False, True))
def test_switch_cross_section_selector(selector_first):
    task = cd.InputSectionDefinition("PARAMS", [
        V("BASE", int),
        *switch("ENERGY.MODE", {
            1: V("A", int, is_optional=False),
            2: V("B", int, is_optional=False),
        }),
    ])
    energy = cd.InputSectionDefinition("ENERGY", [
        V("N", int), GeneratedValueDefinition("MODE", lambda section: section.N()),
    ])
    schema = cd.InputParametersDefinition([task, energy])

    def source(params, n=1):
        sections = [f"PARAMS BASE=0 {params}", f"ENERGY N={n}"]
        return "\n".join(reversed(sections) if selector_first else sections)

    root = schema.read_from_string(source("A=7"))
    assert root.PARAMS.A() == 7
    with pytest.raises(DataValidityError, match="Unknown variant"):
        root.ENERGY.N = 9
    assert root.ENERGY.N() == 1
    assert schema.copy().read_from_string(source("B=8", 2)).PARAMS.B() == 8
    with pytest.raises(pp.ParseBaseException):
        schema.read_from_string(source("A=7 B=8"))


def test_non_strict_unordered_switch():
    schema = _switch_schema([V("MODE", 1), *switch("MODE", {
        1: V("A", int, is_optional=False),
        2: [V("B", gt.Array(int)), V("N", Length("B"))],
    }, strict=False)], ordered=False)
    mixed = "ENERGY MODE=1 A=7 B=3 4"
    with pytest.warns(DataValidityError, match="outside the selected variant") as issues:
        section = schema.read_from_string(mixed + " N=2").ENERGY
    assert len(issues) == 2
    assert_equal(section["B"](), [3, 4])
    with pytest.warns(DataValidityWarning, match="is inactive and will not be saved"):
        native = section.to_string(validate=True)
    assert "B=" not in native and "N=" not in native
    with pytest.raises(DataValidityError, match="outside the selected variant"):
        schema.read_from_string(mixed, report_invalid="raise")
    with pytest.raises(pp.ParseBaseException, match="Missing non-optional"):
        schema.read_from_string("ENERGY MODE=1 B=3 4")


def test_switch_rejects_stored_inactive_values():
    schema = _switch_schema([V("MODE", 1), *switch("MODE", {
        1: V("A", 0), 2: V("B", 0),
    }, strict=False, allow_inactive_values=False)], ordered=False).copy()
    section = schema.create_object().ENERGY
    with pytest.raises(DataValidityError, match="outside the selected variant"):
        section["B"].set(0)
    assert not section["B"].is_set()
    section.A = 0
    with pytest.raises(DataValidityError, match="outside the selected variant"):
        section.MODE = 2
    assert section.MODE() == 1
    with pytest.warns(DataValidityError, match="outside the selected variant") as issues:
        section = schema.read_from_string("ENERGY MODE=1 B=0").ENERGY
    assert len(issues) == 1 and section["B"].is_set()
    with pytest.raises(DataValidityError, match="outside the selected variant"):
        section.validate("setup")
    section.MODE = 2


def test_switch_absent_selector():
    schema = _switch_schema([V("MODE", int, is_required=False), *if_defined(
        "MODE", V("A", int, is_optional=False), V("B", int, is_optional=False)
    )])
    for source, active in (("B=7", "B"), ("MODE=0 A=7", "A")):
        section = schema.read_from_string("ENERGY " + source).ENERGY
        assert section[active].is_allowed() and section[active]() == 7


@pytest.mark.parametrize("absent_branch", (False, True))
def test_switch_transformed_optional_selector(absent_branch):
    def transform(value):
        return (2 if absent_branch else None) if value is None else int(value[0])

    schema = _switch_schema([
        V("MODE", gt.Array(int, length=2), is_optional=True),
        *switch("MODE", {1: V("B", int, is_optional=False), 2: []}, transform),
        V("TAIL", int),
    ])
    section = schema.read_from_string("ENERGY TAIL=4", allow_incomplete=not absent_branch)["ENERGY"]
    assert not section["B"].is_allowed()
    section.validate("set")
    if absent_branch:
        section.validate("setup")
    else:
        with pytest.raises(DataValidityError, match="Unknown variant"):
            section.validate("setup")
    assert schema.read_from_string("ENERGY MODE=1 9 B=7 TAIL=4").ENERGY.B() == 7
    schema["ENERGY"]["MODE"].default_value = np.array([2, 9])
    schema.clear_grammar_cache()
    assert schema.read_from_string("ENERGY TAIL=4").ENERGY.TAIL() == 4


@pytest.mark.parametrize("kwargs,transform,source,key", [
    ({"is_repeated": "REPEATED"}, lambda v: None if v is None else int(v.sum()), "MODE=1 MODE=2", 3),
    ({"is_repeated": "DEFAULTDICT", "default_value": 2}, lambda v: None if v is None else sum(v.values()), "", 2),
    ({"is_repeated": "DEFAULTDICT"}, lambda v: None if v is None else sum(v.values()), "MODE=2 MODE2=3", 5),
    ({}, lambda v: v, "MODE=TEXT", "TEXT"),
])
def test_switch_selector_representation(kwargs, transform, source, key):
    schema = _switch_schema([V("MODE", int, **kwargs),
                             *switch("MODE", {key: V("B", int)}, transform)])
    assert schema.read_from_string(f"ENERGY {source} B=7", allow_dangerous=key == "TEXT").ENERGY.B() == 7


def test_switch_gathered_selector():
    section = _switch_schema([
        *gather(V("HEAD", int), V("MODE", int), name="HEAD_GROUP"),
        *switch("MODE", {1: [*gather(V("X", int), V("Y", int), name="XY_GROUP")], 2: []},
                name="MODE_SWITCH"),
    ])["ENERGY"]
    copied = section.copy(modify={"HEAD": {"type": float}})
    schema = cd.InputParametersDefinition("TEST", [copied])
    # Copy a controlled member to retain its native behavior without sharing
    # structural ownership.
    replacement = schema.copy(modify={"ENERGY": {"add": [section["X"].copy()]}})
    assert replacement.read_from_string("ENERGY HEAD MODE=9.5 1 X Y=7 8").ENERGY.X() == 7
    assert section._parent.read_from_string("ENERGY HEAD MODE=9 1 X Y=7 8").ENERGY.X() == 7
    native = "ENERGY HEAD MODE=9.5 1 X Y=7 8"
    parsed = schema.read_from_string(native).ENERGY
    assert compact(parsed.to_string()) == native
    parsed.MODE = 2
    with pytest.warns(DataValidityWarning, match=r"ENERGY\.[XY] is inactive"):
        assert compact(parsed.to_string()) == "ENERGY HEAD MODE=9.5 2"
    plain = section.copy(remove=["MODE_SWITCH", "HEAD_GROUP", "XY_GROUP"])
    assert cd.InputParametersDefinition([plain]).read_from_string("ENERGY HEAD=9 MODE=2 X=7 Y=8").ENERGY.X() == 7


def test_switch_custom_delimiter():
    schema = _switch_schema([
        V("MODE", 1), *switch("MODE", {1: V("A", int), 2: V("B", int), 3: []}),
        V("NEXT", 1), *switch("NEXT", {1: V("C", int, is_optional=False), 2: V("D", int, is_optional=False)}),
    ])
    schema["ENERGY"].delimiter = pp.Suppress(",")
    cases = (
        ("ENERGY,MODE=2,B=8,NEXT=2,D=9", {"MODE": 2, "B": 8, "NEXT": 2, "D": 9}),
        ("ENERGY,A=4,C=7", {"MODE": 1, "A": 4, "NEXT": 1, "C": 7}),
        ("ENERGY,MODE=3,C=7", {"MODE": 3, "NEXT": 1, "C": 7}),
    )
    for source, expected in cases:
        assert schema.read_from_string(source).ENERGY.to_dict() == expected
    for source in ("ENERGY,MODE=3 C=7", "ENERGY,,A=4,C=7"):
        assert_not_valid(source, schema.grammar())


@pytest.mark.parametrize("cache,count_in_branch", [
    (False, False), (False, True), (128, True), (None, False),
])
def test_switch_with_dependent_count_across_speculative_occurrences(cache, count_in_branch, without_pyparsing_memoization):
    if cache is not False:
        pp.ParserElement.enable_packrat(cache_size_limit=cache)
    count = V("N", int, is_optional=False)
    data = V("DATA", int, is_repeated=True, repeated_count="N", is_optional=False)
    prefix = [] if count_in_branch else [count]
    active = [count, data] if count_in_branch else [data]
    schema = _switch_schema([*prefix, V("MODE", 1), *switch("MODE", {1: active, 2: []}),
                            V("NEXT", 1), *switch("NEXT", {1: V("X", int), 2: V("Y", int)})],
                            is_repeated=True, repeated_delimiter=";")
    source = "ENERGY N=2 DATA=7 DATA=8 NEXT=2 Y=4; N=1 DATA=9 X=5; "
    source += ("MODE=2" if count_in_branch else "N=3 MODE=2") + " X=6"
    _assert_speculative_parses(schema, source)
    rows = schema.read_from_string(source)["ENERGY"]
    assert len(rows) == 3
    assert_equal(rows[0]["DATA"](all_values=True), [7, 8])
    assert_equal(rows[1]["DATA"](all_values=True), [9])
    assert not rows[2]["DATA"].is_allowed()
    assert [rows[0].Y(), rows[1].X(), rows[2].X()] == [4, 5, 6]

