"""Options shared by positron preparation and lifetime calculations."""

from ....common.grammar_types import Keyword
from ...input_parameters_definitions import InputValueDefinition as V


def POSVC():
    return V("POSVC", Keyword({
        "BM": "Native BM correlation potential",
        "DR": "Native DR correlation potential",
        "IPM": "Independent-particle model",
    }), "BM", info="ASA electron-positron correlation potential.")
