"""Ordered-system E(k) and Fermi-surface search, SPR-KKR 9.7."""
import numpy as np
from ...common.configuration_expressions import RequireGreater, Value, Not
from ...common.generated_configuration_definitions import Length
from ...common.grammar_types import Integer, Keyword, SetOf
from ...common.warnings import DataValidityError, DataValidityWarning, only_complete
from ..input_parameters_definitions import InputParametersDefinition, InputValueDefinition as V
from ..task_definition import TaskDefinition
from ..task_file import TaskFile
from .sections import CONTROL, ENERGY, MODE, SITES, STRCONST, TASK, TAU
from .bsf import kpaths


task = TaskDefinition(
    "EKREL",
    supports={"3d", "2d"},
    experimental=True,
    executable="kkrgen",
    mpi=True,
    # KKRGEN opens the band file even for F-SURF, but only writes its header.
    output_files=(TaskFile("{DATASET_ADSI}.bnd", condition=Value("TASK.F-SURF")),),
    result_files=(
        TaskFile("{DATASET_ADSI}.bnd", condition=Not(Value("TASK.F-SURF"))),
        TaskFile("*.bxsf", kind="pattern", condition=Value("TASK.F-SURF")),
    ),
)


@only_complete
def _validate_ekrel(TASK):
    if TASK["F-SURF"](allow_dangerous=False):
        low, high = TASK.EMIN(allow_dangerous=False), TASK.EMAX(allow_dangerous=False)
        eslice = TASK.ESLICE(allow_dangerous=False)
        if eslice is not None and ((low is not None and eslice < low) or (high is not None and eslice > high)):
            yield DataValidityError("EKREL requires EMIN <= ESLICE <= EMAX.",
                                    paths=(("TASK", "EMIN"), ("TASK", "ESLICE"), ("TASK", "EMAX")))
        if TASK.NKDIR(allow_dangerous=False) or TASK.KPATH.is_set():
            yield DataValidityWarning("F-SURF uses the Brillouin-zone grid for the search, but SPR-KKR still initializes the selected k-path.")

    count = TASK.NKDIR(allow_dangerous=False)
    if count is None:
        return
    if count and TASK.KPATH.is_set():
        yield DataValidityWarning("Explicit NKDIR overrides TASK.KPATH.")
    ka = TASK.KA(allow_dangerous=False)
    ke = TASK.KE(allow_dangerous=False)
    if ka is not None and ke is not None:
        for i, (start, end) in enumerate(zip(ka, ke)):
            if np.array_equal(start, end):
                yield DataValidityError(f"KA{i+1}/KE{i+1} must define a nonzero segment.",
                                        paths=(("TASK", "KA", i), ("TASK", "KE", i)))


def definition():
    energy = ENERGY(
        single_contour=True, allow_single_point=True,
        emax=None, grid=1,
    )
    energy["NE"].fixed_value = 1
    energy["EMAX"].set_info("Upper energy for initialization only; defaults to the Fermi energy.")
    return InputParametersDefinition(
        "ekrel",
        [
            CONTROL("EKREL"),
            MODE(),
            TAU(),
            energy,
            SITES(),
            STRCONST(),
            TASK("EKREL", add=[
                    V("NK", Integer(min=2), 1000, is_always_added=False, info="Requested number of k-points; path/grid construction may change it."),
                    V("EMIN", float, 0.01, is_always_added=False, info="Search lower energy in absolute Ry (TASK, not ENERGY)."),
                    V("EMAX", float, 1.0, is_always_added=False,
                      validators=RequireGreater("TASK.EMAX", "TASK.EMIN", "EKREL requires TASK.EMIN < TASK.EMAX."),
                      info="Search upper energy in absolute Ry."),
                    V("NE", Integer(min=2, max=4000), 501, is_always_added=False, info="Number of energies sampled in the search interval."),
                    V("F-SURF", False, info="Search Fermi-surface bands on a whole-Brillouin-zone grid."),
                    V("ESLICE", float, condition=Value("TASK.F-SURF"), is_optional=True, info="F-SURF slice in absolute Ry; omitted means the actual EF."),
                    V("KPATH", Keyword(kpaths), 1, is_always_added=False,
                      info="Predefined k-path for the Bravais lattice."),
                    V("NKDIR", Length("KA", "KE", type=Integer(min=0, max=9)), info="Number of manual segments (maximum 9); omitted for predefined paths."),
                    V("KA", SetOf(float, length=3), is_repeated="NUMBERED", is_optional=True,
                      repeated_count=(1, 9), info="Start of each manual segment in Cartesian coordinates in units of 2π/a."),
                    V("KE", SetOf(float, length=3), is_repeated="NUMBERED", is_optional=True,
                      repeated_count=(1, 9), info="End of each manual segment in Cartesian coordinates in units of 2π/a."),
                ], validators=_validate_ekrel),
        ],
        info="E(k) bands or Fermi-surface search for ordered systems.",
        description="CPA alloys are rejected by SPR-KKR: use BSF for disorder. TASK sets the actual "
                    "energy search and k-path; ENERGY initializes a single energy point. F-SURF uses a "
                    "Brillouin-zone grid instead of a k-path."
    )
