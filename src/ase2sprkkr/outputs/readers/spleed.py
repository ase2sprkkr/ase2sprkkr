"""Native KKRSPEC SPLEED diagrams and their observed INFO milestones."""

from __future__ import annotations

from dataclasses import dataclass
import re

from ...common.process_output_reader import LineProgressParser
from .spec import SpecOutputParser, SpecOutputReader, SpleedDiagram, SpleedIntensity


@dataclass(frozen=True)
class SpleedPointInfo:
    """A parsed, complete record of the first two-column SPLOUT diagram."""

    count: int
    energy_ev: float
    intensity: float
    diagram: str


@dataclass(frozen=True)
class SpleedDiagramInfo:
    """Type and number of two-column records observed in the native output."""

    diagram: str
    points: int


class SpleedOutputParser(SpecOutputParser):
    """Read the first native SPLOUT diagram and report observed milestones."""

    def __init__(self, print_info=False, on_info=None):
        super().__init__(print_info=print_info, on_info=on_info)
        self._started = False
        self._diagram = SpleedDiagram()
        self._finished = False

    @staticmethod
    def format_info(kind, data):
        if kind == "spleed_started":
            return "Preparing SPLEED calculation..."
        if kind == "spleed_diagram":
            return f"SPLEED diagram: {data}"
        if kind == "spleed_point":
            coordinate = f"E = {data.energy_ev:g} eV"
            quantity = "point" if data.count == 1 else "points"
            return (f"SPLEED {data.diagram}: {data.count} {quantity} read "
                    f"({coordinate}, I = {data.intensity:g})")
        if kind == "spleed_diagram_complete":
            return f"SPLEED {data.diagram}: {data.points} {'point' if data.points == 1 else 'points'} read"
        if kind == "spleed_finished":
            return "SPLEED calculation finished"
        return None

    def observe_line(self, line):
        text = line.rstrip("\r\n")
        if not self._started and text.strip():
            self._started = True
            self.emit_info("spleed_started", None)

        diagram = self._diagram
        row = None
        if not diagram.complete:
            first = diagram.name is None
            row = diagram.observe(text)
            if first and diagram.name is not None:
                self.emit_info("spleed_diagram", diagram.name)
            if row is not None and (diagram.points == 1 or diagram.points % 25 == 0):
                self.emit_info("spleed_point", SpleedPointInfo(diagram.points, *row, diagram.name))
            if diagram.complete:
                self.emit_info("spleed_diagram_complete", SpleedDiagramInfo(diagram.name, diagram.points))

        # Completion is an explicit native marker, not inferred from EOF.
        if not self._finished and "program stopped regularly via STOP_REGULAR" in text:
            self._finished = True
            self.emit_info("spleed_finished", None)
        return row

    async def read_output(self, stdout, result):
        rows = []

        def observe(line):
            if (row := self.observe_line(line)) is not None:
                rows.append(row)

        result = await super().read_output(stdout, result, on_line=observe)
        result._captured_spleed_intensity = SpleedIntensity(rows) if rows else None
        result.spleed_info_points = self._diagram.points
        return result


class SpleedProgressParser(LineProgressParser, SpleedOutputParser):
    """Consume arbitrary stdout chunks, including attached-run replays."""


class SpleedOutputReader(SpecOutputReader):
    """Keep the SPEC result and dedicated SPLEED INFO parsing together."""

    parser_class = SpleedOutputParser

    # Native KKRSPEC prints this task-specific section after the FILES block,
    # even for outputs whose earlier generic task selector is TASK = NONE.
    _LEED_HEADER = re.compile(
        rb"(?im)^[ \t]*Spin[ \t]+polaris(?:ed|zed)[ \t]+LEED[ \t]*\r?$"
    )

    @classmethod
    def matches_output(cls, output):
        """Identify native SPLEED by its dedicated calculation section."""
        return cls._LEED_HEADER.search(output) is not None
