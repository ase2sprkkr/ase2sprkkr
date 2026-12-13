"""Values derived from other configuration definitions."""

import copy
import inspect

import pyparsing as pp

from .grammar import Transparent, grammar_build_state, register_grammar_reset


class _DependencySource(Transparent):
    """A dependent grammar needs converted source tokens even during a probe."""

    def __init__(self, expression, state):
        super().__init__(expression)
        self._state = state

    def parseImpl(self, string, loc, do_actions=True):
        return self.expr._parse(string, loc, do_actions or self._state.get("active", False))


class DependentValue:
    """Resolve and evaluate a value derived from other configuration items.

    A plain string denotes one exact definition path and can have an optional
    transform. For a callable, its parameter names denote exact local paths.
    """

    _MISSING = object()

    def __init__(self, value, transform=None):
        if isinstance(value, str):
            if transform is not None and not callable(transform):
                raise TypeError("A dependent-value transform has to be callable")
            self.paths = (value,)
            self.function = transform
        elif callable(value) and transform is None:
            self.function = value
            self.paths = tuple(inspect.signature(value).parameters)
        else:
            raise TypeError(
                "A dependent value has to be a path or a callable"
            )

        if not self.paths:
            raise ValueError("A dependent value needs at least one source")

        self.transforms = ()
        self.hooks = []

    @classmethod
    def create(cls, value):
        """Return an independent dependency description for ``value``."""

        if isinstance(value, cls):
            return value.copy()
        return cls(value)

    def copy(self):
        """Copy the description without copying installed grammar hooks."""

        out = copy.copy(self)
        out.hooks = []
        return out

    def mapped(self, transform):
        """Return a dependency applying ``transform`` to this result."""

        out = self.copy()
        out.transforms = (*self.transforms, transform)
        return out

    def __call__(self, *values):
        value = self.function(*values) if self.function else values[0]
        for transform in self.transforms:
            value = transform(value)
        return value

    @staticmethod
    def _parsed_value(tokens):
        """Extract the value from a configuration-definition parse result."""

        return tokens[0][1]

    def unbind(self):
        """Remove grammar hooks previously installed by :meth:`bind`."""

        for source, hook in self.hooks:
            source.remove_grammar_hook(hook)
        self.hooks = []

    def grammar_state(self):
        """Mark the dependent target as present in this compiled parser."""
        state = grammar_build_state(self)
        state["active"] = True
        return state

    def bind(self, container, callback):
        """Bind a callback receiving the derived value and its parser-local state."""

        self.unbind()
        if container is None:
            return False

        try:
            definitions = tuple(
                container.get_member(path) for path in self.paths
            )
        except KeyError:
            return False

        for index, source in enumerate(definitions):

            def grammar_hook(grammar, index=index):
                # The hook belongs to the definition, but its parse action
                # and the target it updates belong to this compiled grammar.
                state = grammar_build_state(self)
                if "values" not in state:
                    values = state["values"] = [self._MISSING] * len(definitions)

                    def reset():
                        values[:] = [self._MISSING] * len(values)

                    register_grammar_reset(reset)
                else:
                    values = state["values"]

                def parse_action(string, location, tokens):
                    # A standalone source section may not contain the target.
                    if not state.get("active"):
                        return tokens
                    # Memoized matches from a previous dependency state are
                    # invalid after this update, even at the same input offset.
                    if pp.ParserElement._packratEnabled:
                        pp.ParserElement.reset_cache()
                    values[index] = self._parsed_value(tokens)
                    if index == len(values) - 1:
                        if any(value is self._MISSING for value in values):
                            missing = ", ".join(
                                path
                                for path, value in zip(self.paths, values)
                                if value is self._MISSING
                            )
                            raise KeyError(
                                f"Dependent values have not been parsed: {missing}"
                            )
                        callback(self(*values), state)
                    return tokens

                grammar.add_parse_action(parse_action)
                return _DependencySource(grammar, state)

            source.add_grammar_hook(grammar_hook)
            self.hooks.append((source, grammar_hook))
        return True

    def runtime_value(self, item, *, skip_missing=False):
        """Evaluate the dependency for a runtime option or container."""
        values = tuple(item._parent.get_member(path, unknown="fail")()
                       for path in self.paths)
        if skip_missing and any(value is None for value in values):
            return None
        return self(*values)
