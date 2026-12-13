"""Definitions must survive serialization, including their callbacks."""

import pickle

from ...potentials.definitions.potential import potential_definition
from ...common.configuration_expressions import Value
from ..definitions.sections import ENERGY, TAU


def test_definition_pickle():
    definitions = (
        potential_definition,
        TAU(),
        ENERGY(emin=.7, emax=Value("ENERGY.EMIN")),
        ENERGY(eminev=-8., emaxev=5.),
    )
    for definition in definitions:
        restored = pickle.loads(pickle.dumps(definition))
        assert restored.name == definition.name
