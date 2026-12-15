"""
Configuration definitions are classes, that desribes
the syntax of a configuration file, or its parts
(sections or configuration options)

They are able both to parse a file, which results in an
instance of (an instance of :py:class:`ase2sprkkr.common.Configuration`,
e.g. an :py:class:`Option<ase2sprkkr.common.options.Option>` or
:py:class:`Section<ase2sprkkr.common.configuration_containers.Section>`
), or write such object to a file.
"""

import pyparsing as pp
from enum import Enum
import inspect
from typing import Callable, Dict, Iterable, Optional, Union, Any
import itertools
from functools import partial
from threading import RLock
from . import backward_compatibility  # NOQA
import re

from .options import Dummy
from .decorators import cached_property
from .grammar import as_delimiter, Suppress, TokenConverter, GrammarPool, parse_ordered_parts
from .parsing_results import Key, dict_from_parsed
from .grammar_types.basic import Separator, KeywordSeparator
from .repetition import Repeated, RepeatedItemGrammar
from .warnings import DataValidityError, DataValidityWarning, ValidationResult
from .dangerous_values import DangerousValue, DangerousOccurrences
from .configuration_expressions import evaluate


Validator = Callable[[Any, str], Any]
_NO_GENERATED_KEY = object()
_definition_lock = RLock()


class _TreeState(Enum):
    UNFINALIZED = 0
    FINALIZING = 1
    FINALIZED = 2


def _definition_write_condition_always_true(_):
    return True


def _validate_warning_condition(item: Any, why: str) -> Any:
    """Allow a validator to return a warning message directly."""
    condition = item._definition.warning_condition
    if condition is None:
        return None
    result = condition(item, why)
    if result is None or isinstance(result, ValidationResult):
        return result
    return DataValidityWarning(result)


class NotAllowed:
    """Object of this class can be returned as a result of a :func:ConfigurationDefinition.condition"""

    def __init__(self, msg):
        self.msg = msg

    def __str__(self):
        return self.msg

    def __bool__(self):
        """When returned, the value is NOT ALLOWED"""
        return False


class BaseDefinition:
    """This class is a member of definition of configuration, that can be both
    real (holds a value or values) or just virtual.
    Virtual definitions do not store values, generates grammar e.g. using other members
    of the container etc...

    Parameters
    ----------
    name: str
        Name of the value/section

    is_optional: bool or callable
        Whether this element may be omitted from a parsed file. A callable
        accepts the runtime item and is evaluated after parsing.

    condition
       Optional runtime predicate ``condition(item)``. Its result is returned by
       ``item.is_allowed()`` when the item belongs to the selected structure.
    """

    validate_parsed = None
    """Optional callback receiving the runtime option and its section's parsed Values."""

    Repeated = Repeated
    """Supported repetition modes; retained here as part of the public definition API."""

    is_option = True
    """Whether this definition creates a leaf option rather than a container."""

    is_generated = False
    """Whether the runtime option computes its value from other values."""

    is_fixed = False

    is_stored = False
    """Whether this definition has an explicit representation in input files.
    Virtual definitions and non-stored generated values are not stored.
    """

    #
    #
    def _resolve_is_optional(self, is_optional):
        """Resolve an unspecified grammar-optional flag for this definition."""
        return False if is_optional is None else is_optional

    def __init__(self, name, is_optional=None, condition=None, structural_name=None):
        self.name = name
        self.structural_name = name if structural_name is None else structural_name
        self.is_optional = self._resolve_is_optional(is_optional)
        self.condition = condition
        self.grammar_hooks = []
        self._parent = None
        self._tree_state = _TreeState.UNFINALIZED

    def __getstate__(self):
        """Exclude compiled pyparsing grammars from serialized definitions.

        Grammars contain local parse-action closures that cannot be pickled.
        They are derived from the definition and rebuilt lazily after loading.
        """
        state = self.__dict__.copy()
        state.pop("_grammar_cache", None)
        return state

    removable = False
    """Only custom definitions created for a runtime container are removable."""

    is_repeated = Repeated.NO
    """ By default, the configuration items are not repeated """

    structural_owner = None

    def ordered_grammar(self, occurrence, allow_incomplete):
        return occurrence(self)

    def native_members(self, container=None):
        yield self

    def write_member(self, file, container, delimiter):
        return container[self.structural_name]._save_to_file(file, delimiter=delimiter)

    def excluding_control(self, container):
        """Return the structural control that excludes this member, if any."""
        owner = self.structural_owner
        if owner is not None:
            return owner.excluding_control(container) or (
                owner if self.structural_name not in owner.member_names(container) else None)

    @property
    def has_conditional_owner(self):
        owner = self.structural_owner
        return owner is not None and (owner.selector_name is not None or owner.has_conditional_owner)

    def interactive_names(self):
        for i in self.all_names:
            yield re.sub(r"[()]", "", re.sub(r"[-\s.]", "_", i))

    @property
    def all_names(self):
        return (self.name,)

    @cached_property
    def lower_case_names(self):
        return [name.lower() for name in self.all_names]

    def has_name(self, name, lower_case=False):
        return name in (self.lower_case_names if lower_case else self.all_names)

    @property
    def deferred_presence(self):
        """Whether required presence depends on the staged configuration."""
        return (self.has_conditional_owner or self.condition is not None
                or callable(self.is_optional))

    def is_optional_for(self, item):
        """Evaluate whether the runtime item may be omitted from input."""
        if not item.is_allowed():
            return True
        optional = self.is_optional
        return bool(optional(item)) if callable(optional) else bool(optional)

    def clear_grammar_cache(self):
        """Invalidate compiled grammars for this node, its subtree and ancestors.

        Complete structural relationships before finalization; use a copy to
        change them afterwards. Call this explicitly after changing grammar
        parameters. Hook registration handles invalidation automatically.
        """
        def clear_subtree(definition):
            definition.__dict__.pop("_grammar_cache", None)
            if not definition.is_option:
                for member in definition.members():
                    clear_subtree(member)

        clear_subtree(self)
        parent = self._parent
        while parent is not None:
            parent.__dict__.pop("_grammar_cache", None)
            parent = parent._parent

    def add_grammar_hook(self, hook):
        """Register a grammar hook and invalidate affected compiled grammars."""
        self.grammar_hooks.append(hook)
        self.clear_grammar_cache()

    def remove_grammar_hook(self, hook):
        """Remove a grammar hook and invalidate affected compiled grammars."""
        self.grammar_hooks.remove(hook)
        self.clear_grammar_cache()

    def grammar(self, allow_dangerous: bool = False, *, allow_incomplete: bool = False):
        """Return a pool of compiled parsers for the requested parse policy.

        Each concurrent parse borrows its own grammar. Explicit schema edits
        require :meth:`clear_grammar_cache` or a fresh definition.
        """
        self._finalize()
        key = (allow_dangerous, allow_incomplete)
        with _definition_lock:
            cache = self.__dict__.setdefault("_grammar_cache", {})
            if key not in cache:
                builder = self._grammar
                if builder is None:
                    cache[key] = None
                else:
                    cache[key] = GrammarPool(
                        lambda: builder(allow_dangerous, allow_incomplete=allow_incomplete)
                    )
            return cache[key]

    @property
    def _root(self):
        """Root of the definition tree containing this item."""
        return self._parent._root if self._parent is not None else self

    def _finalize(self):
        """Finalize the complete definition tree before its first use."""
        root = self._root
        if root._tree_state is _TreeState.FINALIZED:
            return
        with _definition_lock:
            if root._tree_state is not _TreeState.UNFINALIZED:
                return
            root._tree_state = _TreeState.FINALIZING
            try:
                root.equivalence_switches = []
                root.added_to_parent(None)
            except Exception:
                root._tree_state = _TreeState.UNFINALIZED
                raise
            else:
                root._tree_state = _TreeState.FINALIZED

    @property
    def _grammar(self):
        """Return the grammar. Descendants can redefine this method e.g. to allow
        not to generate the grammar at all.
        This method is implemented by property, that conditionaly returns the
        real method.

        Returns
           func: callable
           Function to generate grammar or None if no grammar is returned
        """
        return self._hooked_grammar

    def has_grammar(self):
        """Returns, whether the definition generates a grammar or not. By default,
        it just check the self._grammar"""
        return self._grammar

    def _hooked_grammar(self, allow_dangerous: bool = False, **kwargs):
        """Generates grammar. Unlike :meth:`grammar`, it does not change the
        global pyparsing state to ensure that the generated grammar will handle
        whitespaces in a propper way. Unlike the :meth:`_create_grammar` method,
        which should contain implementation of the grammar creation, this function
        add the common functionality to the generated grammar (currently,
        just the grammar hooks)
        """
        out = self._create_grammar(allow_dangerous, **kwargs)
        return self._add_hooks_to_grammar(out)

    def _add_hooks_to_grammar(self, grammar):
        """Add registered grammar hooks to a grammar.

        Developer note: the hooks are added even by grammar types, so it
        can not accept definition as argument, if you need it, use the closure
        of the hook to "pass" the argument.
        """
        if self.grammar_hooks:
            for i in self.grammar_hooks:
                hooked = i(grammar)
                if hooked is not None:
                    grammar = hooked
        return grammar

    def added_to_parent(self, parent):
        """Attach this definition to its parent."""
        self._parent = parent

    def get_path(self):
        out = self.structural_name
        if self._parent and self._parent._parent:
            return self._parent.get_path() + "." + out
        return out

    def info(self, *args, **kwargs):
        return "This object is not intended for a direct use."

    def description(self, *args, **kwargs):
        return "This object is not intended for a direct use."

    def _get_init_args_mapping_for_copy(self) -> Dict[str, str]:
        """
        Compute the dictionary that defines the attributes to create a copy of this object
        using the constructor.

        Returns
        -------
        copy: Dict
           The returning dictionary has this structure:
           { name of the argument of the __init__ function : name of the object attribute }
        """

        if "_copy_args" not in self.__class__.__dict__:
            spec = inspect.getfullargspec(self.__class__.__init__)
            self.__class__._copy_args = tuple(
                name for name in (*spec.args[1:], *spec.kwonlyargs)
                if name not in self._copy_excluded_args
            )
        return {
            name: "_" + name if "_" + name in self.__dict__ else name
            for name in self.__class__._copy_args
        }

    def _get_init_args_for_copy(self, **kwargs) -> Dict[str, Any]:
        """Compute the dictionary-kwargs to create copy"""
        out = {k: getattr(self, v) for k, v in self._get_init_args_mapping_for_copy().items()}
        if "name" in kwargs and "structural_name" in out and self.structural_name == self.name:
            out["structural_name"] = None
        out.update(kwargs)
        return out

    def copy(self, **kwargs):
        arguments = self._get_init_args_for_copy(**kwargs)
        return self.__class__(**arguments)

    def create_object(self, container=None):
        """Creates Section/Option/.... object (whose properties I define)"""
        self._finalize()
        return self.result_class(self, container)

    is_independent_on_the_predecessor = True

    _copy_excluded_args = ["container", "grammar_hooks"]

    def enrich(self, option):
        return option

    def accept_value(self, value) -> bool:
        """
        Return, whether a given value is accepted by this type of object.
        Accepting does not mean that the value can be validated. It is a
        base check, that a type of the value is suitable to be used here.
        If it is not -- e.g. single value is assigned to a section -- then
        the container can try to find another object (e.g. contained value
        of the same name) where the value is accepted.
        """
        return True


class RealItemDefinition(BaseDefinition):
    """A base class for a configuration definition, either of an option, or of a container.
    The definition determine the type of value(s) in the configuration/problem-definition file,
    the format of the values, the way how it/they is/are read etc...
    """

    result_class = None
    """ Parsing of the data results in an instance of this class. To be redefined in descendants. """

    is_stored = True
    """Real values and containers are present in input files by default."""

    name_in_grammar = True
    """ Is the name of the value/section present in the file?

   When False, the option/section name is not written to the file at all. The value(s)
   of the option/section is/are then expected to be located in the file
   just after the previous one.

   By default, all options and sections… are named (in the configuration file). However,
   the attribute can be redefined in instantiated objects and/or descendant classes to change
   the behavior.
   """
    info_in_data_description = False

    def __init__(
        self,
        name,
        written_name=None,
        is_optional=None,
        is_hidden=False,
        is_expert=False,
        experimental=False,
        name_in_grammar=None,
        name_format=None,
        info=None,
        description=None,
        name_regex=None,
        condition=None,
        write_condition=None,
        result_class=None,
        is_repeated=False,
        repeated_delimiter=None,
        repeated_count=None,
        repeated_with_name=None,
        warning_condition: Optional[Validator] = None,
        validators: Optional[Union[Validator, Iterable[Validator]]] = (),
        plot=None,
        indent=None,
        structural_name=None,
    ):
        """
        Parameters
        ----------
         name: str or tuple of str
           Public name of the value/section, followed by any alternative names.

         structural_name: str or None
           Unique identity within the parent, used in structural references and paths.
           Defaults to name.

         written_name: str or None
           Native file name, accepted by the parser and used when writing.
           It does not create a runtime alias. Defaults to name.

         is_optional: bool or callable
           If True, the section/value may be omitted from input. A callable
           accepts its runtime item and is evaluated after parsing.

         is_hidden: boolean
           Hidden values are not offered to a user, usually they are
           set by another object (and so a direct setting of their values
           has no sense)

         is_expert: boolean
           Expert values/sections are not required and they are somewhat hidden
           from the user

         experimental: bool
           Whether this value or section is experimental (metadata only).

         name_in_grammar: boolean or None
           If False, there the name of the variable is not printed in the
           configuration file. The variable is recognized by its position.
           If None, the default class value is used

         name_format: str or None
           The way how the name is written

         info: str
           A short help message for the value/section. It will be the perex for description.

         description: str
            The additional informations for the users.

         write_condition
            If defined, write the value, only if write_condition(the option) is True.

         condition
            Optional semantic predicate ``condition(item)``.

         result_class
            Redefine the class that holds data for this option/section.

         is_repeated: bool or string
          The section can be repeated.
          If a non-empty string is given, the values are divided by the string.

         repeated_delimiter: string
            The delimiter used between repeated instances of self, if not repeated_with_name

         repeated_count: string or int or tuple or callable
            The number of repetitions, or a (minimum, maximum) tuple. If string, the repetition is given from the parsed value at that exact
            path; ``..`` selects the parent section (for example ``..NPAN``). If callable, the function is called
            on the values of the local options named by its parameters.

         repeated_with_name: bool
            If True, the whole value-name pair is repeated

         warning_condition
            A validator accepting the runtime item and validation reason, like
            ``validators``. Returns None, one ValidationResult, or a message
            wrapped in DataValidityWarning.

         validators
            A callable or an iterable of callables accepting the runtime item
            and the validation reason (``set``, ``parse``, ``setup`` or ``save``). Validators return a
            :class:`DataValidityWarning`, :class:`DataValidityError`, an
            iterable of such issues, or None. Return fresh diagnostic instances;
            errors without a path receive the option path when emitted.
            Use `only_complete` for completeness checks that must not reject
            a setting transaction with setup=True. For checks that depend on
            the phase, include assignment checks in both set and setup, and
            mark additional setup-only errors with complete_only=True.

          indent
            Vytiskne daný string před názvem
        """
        if isinstance(name, (tuple, list)):
            self._aliases = tuple(name[1:])
            name = name[0]
        else:
            self._aliases = ()
        super().__init__(name, is_optional, condition, structural_name=structural_name)
        self.written_name = written_name


        """ The name of the option/section """
        self.name_regex = name_regex
        self.is_expert = is_expert
        self.experimental = experimental
        self.is_hidden = is_hidden
        self.write_condition = write_condition or _definition_write_condition_always_true
        if name_in_grammar is not None:
            self.name_in_grammar = name_in_grammar
        self._info = info
        """ A short help text describing the content for the users. """
        self._description = description
        """ A longer help text describing the content for the users. """
        if result_class:
            self.result_class = result_class
        self.warning_condition = warning_condition
        if validators is None:
            self.validators = ()
        elif callable(validators):
            self.validators = (validators,)
        else:
            self.validators = tuple(validators)
            if not all(callable(validator) for validator in self.validators):
                raise TypeError("validators must be callable")
        if indent:
            if name_format is not None:
                raise ValueError("You can not specify both name_format and indent")
            name_format= indent + "{}"
        self.name_format = name_format
        self.plot = plot

        self.is_repeated = self.Repeated.create(is_repeated, self.default_repeated_type)
        if self.is_repeated.is_numbered and repeated_with_name and not self.name_in_grammar:
            raise ValueError("Repeated numbered items have to have its name in the grammar")
        self._repeated_delimiter = (
            as_delimiter(repeated_delimiter) if repeated_delimiter is not None else None
        )
        self.repeated_count = RepeatedItemGrammar.create(is_repeated, repeated_count)
        self.repeated_with_name = repeated_with_name

    default_repeated_type = Repeated.REPEATED

    @property
    def repeated_delimiter(self):
        if self._repeated_delimiter is not None:
            return self._repeated_delimiter
        if self.repeated_with_name and self._parent:
            return self._parent.delimiter
        return pp.Empty().set_name("")

    @property
    def repetition_is_block(self):
        """Whether the grammar must consume the occurrences as one block."""
        return (not self.repeated_with_name or self._repeated_delimiter is not None
                or self._parent is None or self._parent.force_order
                or not self.is_independent_on_the_predecessor)

    def added_to_parent(self, parent):
        super().added_to_parent(parent)
        if self.is_repeated and self.repetition_is_block:
            self.repeated_count.apply_hooks(parent)

    @property
    def all_names(self):
        """Structural name, public name and additional aliases."""
        return tuple(dict.fromkeys((self.structural_name, self.name, *self._aliases)))

    def enrich(self, option):
        if self.plot:
            if not isinstance(self.plot, tuple):
                plot = (self.plot, lambda self,**kwargs: 1)
            else:
                plot = self.plot
            option.plot = lambda **kwargs: plot[0](option, **kwargs)
            option.number_of_plots = lambda **kwargs: plot[1](option, **kwargs)
            option.plot.__doc__ = " Plot the data."
            option.number_of_plots.__doc__ = " Return the number of plots to draw."

    def option_attribute_index(self, name):
        """Return an index exposed as ``option.<name>``, or ``None``."""
        return None

    @property
    def written_name(self):
        return self.__dict__.get("_written_name", self.__dict__.get("written_name")) or self.name

    @written_name.setter
    def written_name(self, value):
        self._written_name = value

    @property
    def formated_name(self):
        name = self.written_name
        if self.name_format:
            return self.name_format.format(name)
        return name

    def run_validators(self, item: Any, why: str) -> None:
        """Run validators for runtime ``item`` during ``why``."""
        for validator in itertools.chain(self.intrinsic_validators, self.validators):
            ValidationResult.emit(validator(item, why),
                                  path=item._get_path if self.is_option else None)

    def get_generated(self, option: Any, key: Any = _NO_GENERATED_KEY) -> Any:
        """Invoke a generated getter using its section-oriented API."""
        if key is _NO_GENERATED_KEY:
            return self.getter(option._parent)
        return self.getter(option._parent, key)

    def stage_generated(
        self,
        option: Any,
        transaction: Any,
        value: Any,
        key: Any = _NO_GENERATED_KEY,
    ) -> None:
        """Invoke a generated setter using its section-oriented API."""
        if key is _NO_GENERATED_KEY:
            self.setter(option._parent, value)
        else:
            self.setter(option._parent, value, key)

    intrinsic_validators = (_validate_warning_condition,)

    def all_names_in_grammar(self):
        if not self.name_in_grammar:
            return
        yield from self.all_names
        if self.written_name not in self.all_names:
            yield self.written_name

    def unpack_value(self, value):
        """Expose a stored value without interpreting dangerous whole values as collections."""
        if isinstance(value, DangerousOccurrences):
            return self.is_repeated.type.map(value(), DangerousValue.unwrap)
        return DangerousValue.unwrap(value)

    def allow_duplication(self):
        """Can be the item repeated in the output file"""
        return False

    @property
    def is_independent_on_the_predecessor(self):
        """Some value have to be positioned just after their predecessor
        in the output.
        """
        return self.name_in_grammar

    def info(self, generic: bool = True) -> str:
        """Return short help string.

        Parameters
        ----------
        generic
          If the definition has no help specified and generic is True, return a (not saying much) generic help string
        """
        out = self._info
        if not out:
            if generic:
                out = self._generic_info()
            else:
                out = ""
        return out

    def set_info(self, info):
        """Set the short help text for this definition."""
        self._info = info

    _description_indentation = "    "
    """ Nested levels of description will be indented using this 'prefix' """

    def description(self, verbose: bool = True, show_hidden=False, prefix: str = ""):
        """
        Parameters
        ----------
        verbose: bool
          If true, add also detailed documentation of all included items (e.g. members of a container)

        show_hidden: bool
          If ``False`` (default), do not show descriptions of hidden members.

        prefix
          The string, with with each line will begin (commonly the spaces for the indentation).
        """
        out = [prefix + self.info().replace("\n", "\n" + prefix), prefix]

        # out.append(f"{prefix}Data description\n"
        #            f"{prefix}----------------")

        out.append(self.data_description(verbose, show_hidden, prefix))
        if self._description:
            out.append("\n")
            out.append(prefix + self._description.replace("\n", "\n" + prefix))
        return "\n".join(out)

    def _grammar_of_name(self):
        """
        Return grammar for the name (and possible alternative names etc.)
        """
        numbering = self.is_repeated.grammar_numbering
        if self.name_regex:
            reg = pp.Regex(self.name_regex)
            if self.do_not_skip_whitespaces_before_name:
                reg.leave_whitespace()
            names = [pp.Regex(self.name_regex)]
        else:
            names = self.all_names_in_grammar()
            keyword = pp.CaselessLiteral if numbering else pp.CaselessKeyword
            if self.do_not_skip_whitespaces_before_name:
                names = [keyword(i).leave_whitespace() for i in names]
            else:
                names = [keyword(i) for i in names]
        if len(names) > 1:
            name = pp.Or(names)
            if self.do_not_skip_whitespaces_before_name:
                name = name.leave_whitespace()
        else:
            name = names[0]
        if self.is_repeated:
            if numbering:
                idx = pp.Word(pp.nums)
                upper = self.repeated_count.fixed_limits[1] if self.is_repeated.is_array else None
                idx.add_condition(lambda _s, _loc, t: 1 <= int(t[0]) and
                                  (upper is None or int(t[0]) <= upper),
                                  message="Numbered index out of bounds")
                if numbering.has_default:
                    name += pp.Optional(idx, default="def")
                else:
                    name += idx
                name += pp.WordEnd(pp.alphanums + "_")
        name.set_parse_action(lambda _s, _loc, x: self.is_repeated.key_type(self.structural_name, *x.asList()[1:]))
        return name

    def _tuple_with_my_name(self, expr, delimiter=None, has_value: bool = True, name_in_grammar=None):
        """Create the grammar returning tuple (self.structural_name, <result of the expr>)

        Parameters
        ----------
        expr
          Pyparsing expresion for the value of the option/section
        delimiter
          Pyparsing expression for the name-value delimiter
        has_value
          If False, do not add the parsed value to the results.
          This can be used e.g. for separators (see :class:`ase2sprkkr.common.grammar_types.Separator`) etc.
        """
        from ase2sprkkr.common.value_definitions import ValueDefinition
        if self.name_in_grammar if name_in_grammar is None else name_in_grammar:
            name = self._grammar_of_name()
            if delimiter:
                name += delimiter
            name.suppress()
            out = name - expr
            if has_value:
                out.add_parse_action(lambda _s, _loc, x: tuple(x) )
            else:
                out = Suppress(out)
        else:
            if has_value:
                out = TokenConverter(expr)

                def tupled(_s, _loc, x):
                    v = x[0]
                    if isinstance(v, pp.ParseResults):
                        v = v.asList()
                    return (self.is_repeated.key_type(self.structural_name), v)

                out.add_parse_action(tupled)
            else:
                out = Suppress(out)
        return out

    do_not_skip_whitespaces_before_name = False

    def _get_init_args_for_copy(self, **kwargs):
        out = super()._get_init_args_for_copy(**kwargs)
        if self._aliases and "name" in out and "name" not in kwargs:
            out["name"] = (self.name, *self._aliases)
        if not self.is_repeated and kwargs.get("is_repeated") and "repeated_count" in out and "repeated_count" not in kwargs:
            out["repeated_count"] = None
        return out

    _copy_excluded_args = BaseDefinition._copy_excluded_args + ["expert", "indent"]


class VirtualDefinition(BaseDefinition):
    """Base class for a definition, that do not have value, just control
    the flow of the parsing"""

    is_hidden = True
    is_expert = False
    info_in_data_description = True
    counter = 1
    item_type = "control item"

    def data_description(self, verbose=False, show_hidden=False, prefix=""):
        return f"{prefix}{self.name} ({self.item_type})"

    def create_object(self, container=None):
        return Dummy(self, container)

    def __init__(self, name=None, template=None, is_optional=False, condition=None):
        if not name:
            if not template:
                template = self.__class__.__name__.upper()
            name = f"_{template}_{VirtualDefinition.counter}"
            VirtualDefinition.counter += 1
        super().__init__(name, is_optional, condition)

    def all_names_in_grammar(self):
        return iter(())


class ControlDefinition(VirtualDefinition):
    """A native structural node owning definitions but no runtime object."""

    create_object = None
    _grammar = None
    selector_name = None

    def member_names(self, container=None):
        """All declared members, or the selected members of a runtime container."""
        raise NotImplementedError

    def added_to_parent(self, parent):
        super().added_to_parent(parent)
        if parent is not None:
            for name in self.member_names():
                member = parent[name]
                owner = member.structural_owner
                if owner is not None and owner is not self:
                    raise ValueError(f"Multiple structural owners of {name}")
                member.structural_owner = self


class Gather(ControlDefinition):
    """Group names followed by their values into one indivisible native occurrence.

    The grammar may omit the occurrence if all members are potentially optional;
    runtime presence uses each member's effective optionality.
    """

    def __init__(self, items, name=None, name_delimiter=" ", value_delimiter="\t", value_delimiter_grammar=""):
        self.items = tuple(items)
        super().__init__(name or f"_GATHER_{self.items[0]}")
        self.name_delimiter = name_delimiter
        self.value_delimiter = value_delimiter
        self.value_delimiter_grammar = value_delimiter_grammar

    def member_names(self, container=None):
        return self.items

    def added_to_parent(self, parent):
        super().added_to_parent(parent)
        if parent is not None:
            items = [parent[name] for name in self.items]
            self.is_optional = all(item.is_optional or item.condition is not None for item in items)
            self.is_independent_on_the_predecessor = (any(item.name_in_grammar for item in items)
                                                      or items[0].is_independent_on_the_predecessor)

    def _grammar(self, allow_dangerous=False, *, allow_incomplete=False, **kwargs):
        items = [self._parent[name] for name in self.items]
        parts = [pp.Suppress(item._grammar_of_name()) for item in items if item.name_in_grammar]
        delimiter = bool(parts)
        for item in items:
            parts.append(item._grammar(
                allow_dangerous, allow_incomplete=allow_incomplete,
                name_value_delimiter=delimiter, name_in_grammar=False,
            ))
            delimiter = self.value_delimiter_grammar
        return pp.And(parts)

    def write_member(self, file, container, delimiter):
        items = [container[name] for name in self.items]
        values = [item._written_value() for item in items]
        if not any(write for _, write in values) and all(
                item._definition.is_optional_for(item) for item in items):
            return False
        if not all(write for _, write in values):
            raise NotImplementedError("Gathered values have to be always written")
        names = self.name_delimiter.join(item._definition.formated_name
                                        for item in items if item._definition.name_in_grammar)
        if names:
            first = items[0]._definition
            first.write_name(file, names, delimiter)
            delimiter = str(first.delimiter)
        else:
            file.write(str(delimiter))
            delimiter = ""

        for item, (val, _) in zip(items, values):
            if not item._definition.write_value(file, item, val, delimiter):
                raise NotImplementedError("Gathered values have to be always written")
            delimiter = self.value_delimiter
        return True


def gather(first, *members, **kwargs):
    """Declare one structural group followed by its member definitions."""
    items = (first, *members)
    return (Gather(tuple(item.structural_name for item in items), **kwargs), *items)


def _identity(value):
    return value


def switch(item, values, condition=_identity, name=None, strict=True, allow_inactive_values=True,
           equivalence=()):
    """Declare one definition per identity and ordered branches referencing them.

    The selector transformation receives None for an absent value; return a
    branch key or an unmapped key, rather than relying on suppressed exceptions.
    """
    definitions = {}
    branches = {}
    for key, branch in values.items():
        if isinstance(branch, str):
            branches[key] = branch
            continue
        if not isinstance(branch, (list, tuple)):
            branch = (branch,)
        names = []
        for member in branch:
            if isinstance(member, str):
                names.append(member)
                continue
            if member.structural_name in definitions:
                raise ValueError(f"Duplicate switch definition {member.structural_name}")
            definitions[member.structural_name] = member
            names.append(member.structural_name)
        branches[key] = tuple(names)

    for key, branch in branches.items():
        if isinstance(branch, str):
            visited = {key}
            while isinstance(branch, str):
                if branch in visited:
                    raise ValueError(f"Invalid switch branch alias {key!r}")
                visited.add(branch)
                branch = branches[branch]
        # A nested control occupies one position, not one per declared child.
        owned = {child for name in branch if isinstance(definitions[name], ControlDefinition)
                 for child in definitions[name].member_names()}
        branches[key] = tuple(name for name in branch if name not in owned)
    return (Switch(item, branches, condition, name, strict, allow_inactive_values,
                   equivalence), *definitions.values())


def _case_selector(predicates, container):
    for index, predicate in enumerate(predicates):
        if evaluate(predicate, container):
            return index


def case(values, *, name=None, strict=True, allow_inactive_values=True, equivalence=()):
    """Declare variants selected by the first matching predicate, in insertion order.

    Use True as the final, unconditional branch. Like callable switch selectors,
    case is supported in unordered containers. The predicates receive the
    runtime container and must be pickleable.
    """
    predicates = tuple(values)
    if not predicates or predicates[-1] is not True or any(
        not callable(predicate) for predicate in predicates[:-1]
    ):
        raise ValueError("case requires callable predicates followed by a True fallback")
    return switch(partial(_case_selector, predicates), dict(enumerate(values.values())),
                  name=name, strict=strict, allow_inactive_values=allow_inactive_values,
                  equivalence=equivalence)


def _if_defined_helper(value):
    return None if value is None else True


def if_defined(item, values, not_values=(), name=None):
    return switch(item, {None: not_values, True: values}, _if_defined_helper,
                  name or f"IF_{item}")


def if_not_defined(item, values, not_values=(), name=None):
    return if_defined(item, not_values, values, name)


class _SwitchGrammar(pp.ParseExpression):
    """Select a branch from this ordered sequence's accumulated tokens."""

    needs_prefix = True

    def __init__(self, members, branches, select, allow_incomplete):
        super().__init__(members.values(), savelist=True)
        self._indices = {name: i for i, name in enumerate(members)}
        self._select = select
        self._may_return_empty = allow_incomplete or any(
            all(members[name].mayReturnEmpty for name in branch if name in members) for branch in branches)

    def parse_ordered(self, string, start, loc, tokens, do_actions):
        branch = self._select(tokens)
        if branch is None:
            raise pp.ParseException(string, loc, self.errmsg, self)
        parts = [self.exprs[self._indices[name]] for name in branch if name in self._indices]
        return parse_ordered_parts(parts, string, start, loc, tokens, do_actions)

class Switch(ControlDefinition):
    """A variant structural sequence over the containing schema's definitions.

    Dotted selector paths are root-relative. Callable selectors receive the
    runtime container. Both are supported only in unordered containers.
    Unordered members must be recognizable independently of the selected branch.
    In unordered containers, strict=False reports inactive input members
    as semantic validation errors rather than parse errors.
    Stored inactive values warn on save; allow_inactive_values=False rejects them.
    Aliases select active members; use internal names to access inactive members.
    Shared aliases must have distinguishable native grammars in unordered containers.
    Equivalences transfer explicit values only on a change of active branch.
    Dense repeated pairs transfer the whole collection; mixed pairs share the
    first occurrence. Preserve unrelated occurrences and failed transfers.
    Explicit edits to an active option clear its entire inactive equivalent.
    Repeated containers are unsupported; pairs must be independent and must
    not affect branch selection or member availability.
    """

    def __init__(self, selector_name, values, condition=_identity, name=None, strict=True,
                 allow_inactive_values=True, equivalence=()):
        super().__init__(name or (None if callable(selector_name) else f"_SWITCH_{selector_name}"))
        self.selector_name = selector_name
        self._condition = condition
        self.values = {key: tuple(branch) for key, branch in values.items()}
        self.strict = strict
        self.allow_inactive_values = allow_inactive_values
        self.equivalence = tuple(map(tuple, equivalence))

    def _selection(self, container):
        """Return the selector value and the item responsible for its diagnostics."""
        if callable(self.selector_name):
            return self.selector_name(container), container
        if "." in self.selector_name:
            selector = container._root.get_member(
                self.selector_name, unknown=None, lower_case=False
            )
        else:
            selector = container[self.selector_name]
        return selector(all_values=True), selector

    def member_names(self, container=None):
        if container is not None:
            return self.select_branch(self._selection(container)[0]) or ()
        return dict.fromkeys(itertools.chain.from_iterable(self.values.values()))

    def native_members(self, container=None):
        for name in self.member_names(container):
            yield from self._parent[name].native_members(container)

    def resolve_alias(self, container, name):
        """Select a visible member of the active branch exposing the given alias."""
        name = name.lower()
        for member in self.native_members(container):
            if not member.is_hidden and (member.has_name(name, True)
                                        or name in map(str.lower, member.interactive_names())):
                return container[member.structural_name]

    def select_branch(self, value):
        """Transform the selector (including None); distinguish no branch from ()."""
        return self.values.get(self._condition(value))

    def active_equivalences(self, container):
        """Map active options to their excluded alternatives."""
        owner = container
        while owner._parent is not None:
            if not owner.is_allowed():
                return {}
            owner = owner._parent
        out = {}
        for first, second in self.equivalence:
            a, b = container[first], container[second]
            if a.is_allowed() and b.excluding_control() is self:
                out[a] = b
            elif b.is_allowed() and a.excluding_control() is self:
                out[b] = a
        return out

    def transfer_equivalences(self, container, previous, transaction):
        for target, source in self.active_equivalences(container).items():
            edited = transaction.last_explicit_edit(source, target)
            if edited is target:
                if source.is_set():
                    source.stage(transaction, None, _source="equivalent")
            elif previous.get(source) is target:
                transferred = source._stage_transfer_to(target, transaction)
                if not transferred and edited is source and source.is_set() and target.is_set():
                    target.stage(transaction, None, _source="equivalent")

    def ordered_grammar(self, occurrence, allow_incomplete):
        members = {name: grammar for name in self.member_names()
                   if (grammar := self._parent[name].ordered_grammar(occurrence, allow_incomplete)) is not None}
        if not members:
            return
        selector = self._parent[self.selector_name]

        def choose(tokens):
            pairs = [(key, value) for key, value in tokens
                     if (key.key if isinstance(key, Key) else key) == self.selector_name]
            if pairs:
                parsed = dict_from_parsed(pairs)
                value = parsed.get(self.selector_name, parsed.checks.get(self.selector_name))
                if value is not None and selector.is_repeated and not selector.is_generated:
                    value = selector.assemble(value)
            elif selector.is_generated or callable(selector.default_value):
                return () if allow_incomplete else None
            else:
                value = selector.normalize_default(selector.default_value)
            branch = self.select_branch(selector.unpack_value(value))
            return () if branch is None and not pairs and allow_incomplete else branch

        return _SwitchGrammar(members, self.values.values(), choose, allow_incomplete).set_name(
            f"<variant of {self.selector_name}>")

    def validate_inactive_member(self, item, present):
        """Return whether a structural violation was reported."""
        if not present and (self.allow_inactive_values or not item.has_stored_value()):
            return False
        path = item._get_path()
        message = f"Input item {path} is outside the selected variant"
        if present and self.strict:
            raise pp.ParseException(message)
        ValidationResult.emit(DataValidityError(message, path=tuple(path.split("."))))
        return True

    def validate_structure(self, container, why):
        if self.excluding_control(container) is not None:
            return
        value, selector = self._selection(container)
        if (value is not None or why in ("setup", "save")) and self.select_branch(value) is None:
            return DataValidityError(
                f"Unknown variant of {self.name}: {value!r}", path=selector._get_path(),
                complete_only=value is None
            )

    def added_to_parent(self, parent):
        super().added_to_parent(parent)
        if parent is None:
            return
        if parent.force_order and (callable(self.selector_name) or "." in self.selector_name):
            raise ValueError("Callable and cross-section switch selectors require an unordered container")
        if self.validate_structure not in parent.intrinsic_validators:
            parent.intrinsic_validators += (self.validate_structure,)
        if self.equivalence:
            if any(parent[name].is_repeated.is_dict for pair in self.equivalence for name in pair):
                raise ValueError("Switch equivalences require scalar or dense repeated options")
            path = []
            while not parent.is_repeated and parent._parent is not None:
                path.append(parent.structural_name)
                parent = parent._parent
            if parent.is_repeated:
                raise ValueError("Switch equivalences require non-repeated containers")
            parent.equivalence_switches.append((tuple(reversed(path)), self))

class SeparatorDefinition(VirtualDefinition):
    """Basic class for separators"""

    def __repr__(self):
        return "<SEPARATOR>"

    _copy_excluded_args = VirtualDefinition._copy_excluded_args + ["length"]

    def __init__(self, separator_type=None, length=None, write_condition=None, name=None):
        super().__init__(name=name, template="SEPARATOR")
        self.write_condition = write_condition
        if separator_type is not None:
            if length is not None:
                separator_type = Separator(char=separator_type, length=length)
            if isinstance(separator_type, str):
                separator_type = KeywordSeparator(separator_type)
            self.separator_type = separator_type

    def _create_grammar(self, allow_dangerous=False, *, allow_incomplete=False):
        return pp.Suppress(self.separator_type.grammar())

    def _save_to_file(self, file, value, name_in_grammar=None, delimiter=""):
        if self.write_condition and not self.write_condition(value):
            return False
        if not value.is_allowed():
            return False
        if delimiter:
            file.write(str(delimiter))
        self.separator_type.write(file, None)
        return True
