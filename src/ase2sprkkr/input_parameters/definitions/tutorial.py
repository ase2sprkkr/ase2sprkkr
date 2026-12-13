"""SPR-KKR diagnostic and tutorial calculations."""
from ...common.configuration_definitions import switch
from ...common.configuration_expressions import And, Equal, ErrorIf, If, In, NotIn, Or, RequireGreater, Value
from ...common.grammar_types import Integer, Keyword, Real
from ...common.warnings import DataValidityError, only_complete
from ..input_parameters_definitions import (
    InputParametersDefinition, InputValueDefinition as V,
)
from ..task_definition import TaskDefinition
from .sections import CONTROL, TASK, TAU, ENERGY, SITES, MODE, CPA, STRCONST, SCF_FULLPOT
from .sections.energy import conditional_energy_parameters

TUTORIAL_TASKS = {
    "YLM": "Plot a real spherical harmonic, with positive and negative parts separated",
    "JLX": "Plot spherical Bessel j_l(x) and Neumann n_l(x) functions",
    "JLX-ASYMPT": "Compare spherical Bessel/Neumann functions with small- or large-x asymptotes",
    "CHR-POT": "Plot stored potential, charge/spin density and FULLPOT shape functions",
    "POT-DECOMP": "Decompose an ASA potential; input XC must be VBH, MJW or VWN",
    "POT-XC": "Compare VBH, MJW, VWN and PBE XC potentials on the same stored ASA density",
    "RWF-L": "Compare regular scalar-relativistic radial wave functions for different l at EMIN",
    "RWF-E": "Compare regular scalar-relativistic radial wave functions across energies for one l",
    "CORE-ALL": "Plot nonmagnetic core states of potential type 1; ASA with occupied core shells required",
    "DOS-FEG": "Single-site DOS with constant V=0.0001 Ry and B=0 (free-electron demonstration)",
    "DOS-SS": "Single-site DOS using the supplied potential",
    "DOS-CLU": "DOS using an explicitly configured real-space cluster",
    "DOS-BULK": "DOS using an explicitly configured periodic BZ integration",
    "GEN": "General DOS/observable calculation with the supplied potential and TAU settings",
}


task = TaskDefinition(
    "TUTORIAL",
    supports={"3d", "2d"},
    experimental=True,
    executable="kkrgen",
    mpi=False,
)


rwf = In("TASK.TUT-TASK", ("RWF-L", "RWF-E"))
dos = In("TASK.TUT-TASK", ("DOS-FEG", "DOS-SS", "DOS-CLU", "DOS-BULK", "GEN"))
asa = Or(rwf, In("TASK.TUT-TASK", ("POT-DECOMP", "POT-XC", "CORE-ALL")))
cluster_flags = Or(Value("TAU.CLUSTER"), Value("TAU.MOL"))


@only_complete
def _validate_m(option):
    m, l = option(allow_dangerous=False), option._parent.L(allow_dangerous=False)
    if m is not None and l is not None and abs(m) > l:
        return DataValidityError("YLM requires abs(M)<=L; native silently clamps M.")


@only_complete
def _validate_l(option):
    if option._parent["TUT-TASK"]() == "RWF-E":
        l = option(allow_dangerous=False)
        nl = option._root.SITES.NL(allow_dangerous=False)
        if l is not None and nl is not None and len(nl) and l >= max(nl):
            return DataValidityError("RWF-E requires L<NL; native clamps L to NL-1.")


@only_complete
def _validate_energy(energy):
    if not (rwf(energy) or dos(energy)):
        return
    grids, counts = energy.GRID(allow_dangerous=False), energy.NE(allow_dangerous=False)
    if (grids is not None and len(grids) != 1 or counts is not None and len(counts) != 1
            or energy._root.has_separate_single_site_energy_contour()):
        yield DataValidityError("RWF and TUTORIAL DOS require a single energy mesh without SPLITSS.")
    if rwf(energy):
        if grids is not None and grids.tolist() != ["3"]:
            yield DataValidityError("RWF uses the fixed GRID=3 energy path (native EPATH(3)).")
        if energy.EMINEV.is_set() or energy.EMAXEV.is_set():
            yield DataValidityError("RWF rereads absolute EMIN/EMAX in Ry and ignores EMINEV/EMAXEV.")
        low, high = energy.EMIN(allow_dangerous=False), energy.EMAX(allow_dangerous=False)
        if low is None or high is None or high <= low:
            yield DataValidityError("RWF requires absolute EMAX>EMIN.")
    elif energy.ImE(allow_dangerous=False) is not None and energy.ImE(allow_dangerous=False) < 0:
        yield DataValidityError("DOS ImE must be nonnegative.")


@only_complete
def _validate_tau(tau):
    task_name = tau._root.TASK["TUT-TASK"]()
    cluster = cluster_flags(tau) or tau.BZINT() == "CLUSTER"
    if task_name in ("DOS-FEG", "DOS-SS") and (cluster or tau.KKRMODE() != "STANDARD"):
        yield DataValidityError("DOS-FEG/DOS-SS require STANDARD KKR without a cluster to use native tau=t.")
    elif task_name == "DOS-CLU":
        if not cluster:
            yield DataValidityError("DOS-CLU needs TAU.CLUSTER, MOL or BZINT=CLUSTER; its name alone does not configure a cluster.")
        if tau.CLURAD() is None and tau.NSHLCLU() is None:
            yield DataValidityError("DOS-CLU requires TAU.CLURAD or NSHLCLU.")
    elif task_name == "DOS-BULK" and (cluster or tau.BZINT() not in ("POINTS", "WEYL")):
        yield DataValidityError("DOS-BULK requires periodic POINTS or WEYL integration.")


def definition():
    task_section = TASK("TUTORIAL", add=[
        V("TUT-TASK", Keyword(TUTORIAL_TASKS), "YLM", is_always_added=True,
          info="Select the native educational or diagnostic calculation."),
        *switch("TUT-TASK", {
            "YLM": [
                V("L", Integer(min=0), 2, validators=_validate_l,
                  info="Orbital angular momentum l for YLM or RWF-E."),
                V("M", int, 0, validators=_validate_m, info="Magnetic quantum number m of the real spherical harmonic."),
            ],
            "JLX": [
                V("LMAX", Integer(min=0, max=4), 2, info="Largest l in JLX plots."),
                V("NX", Integer(min=2), 300, info="JLX mesh point count."),
                V("XMIN", Real(min=0.001), 0.001,
                  is_fixed=And(Equal("TASK.TUT-TASK", "JLX-ASYMPT"),
                               Equal("TASK.X-RANGE", "SMALL")),
                  info="Lower bound of the argument; SMALL asymptote fixes it to 0.001."),
                V("XMAX", 5.0, validators=RequireGreater("TASK.XMAX", "TASK.XMIN"),
                  info="Upper bound of the argument."),
            ],
            "JLX-ASYMPT": [
                "LMAX", "NX", "XMIN", "XMAX",
                V("X-RANGE", Keyword("SMALL", "LARGE"), "SMALL", info="JLX-ASYMPT limit."),
            ],
            "RWF-L": [
                V("ITSEL", Integer(min=1), 1, info="Atomic type whose radial wave functions are plotted."),
                V("NORMALISATION", Keyword("1", "MST"), "1",
                  info="RWF: 1 normalizes the plotted real radial part; MST retains multiple-scattering normalization."),
            ],
            "RWF-E": ["L", "ITSEL", "NORMALISATION"],
            "CHR-POT": [],
            "POT-DECOMP": [],
            "POT-XC": [],
            "CORE-ALL": [],
            "DOS-FEG": [],
            "DOS-SS": [],
            "DOS-CLU": [],
            "DOS-BULK": [],
            "GEN": [],
        }, strict=False),
    ])
    scf = SCF_FULLPOT(
        info="Native potential format takes precedence; POT-DECOMP/POT-XC/CORE-ALL and RWF require ASA.")
    scf["FULLPOT"].validators += (ErrorIf(And(asa, Value("SCF.FULLPOT")),
        "This TUTORIAL branch requires ASA; native FULLPOT is unsupported or inconsistent."),)
    mode = MODE(If(rwf, "SREL", "FREL"), is_expert=False, is_optional=False)
    mode["MODE"].is_always_added = True
    mode["MODE"].validators += (ErrorIf(And(rwf, NotIn("MODE.MODE", ("NREL", "SREL", "SP-SREL"))),
        "RWF uses WAVFUN_READ_SRA; choose NREL, SREL or SP-SREL."),)
    tau = TAU(bzint=If(cluster_flags, "CLUSTER", "POINTS"))
    tau["KKRMODE"].default_value = "STANDARD"
    tau["KKRMODE"].is_always_added = True
    tau.validators += (_validate_tau,)
    energy = ENERGY(
        emin=If(rwf, 1e-7, -0.2), emax=1.0,
        grid=If(Or(rwf, dos), ["3"], ["0"]),
        ne=If(rwf, [10], If(dos, [300], [1])),
        ime=If(dos, 0.01, 0.0),
        split_grid_condition=Or(dos, Value("CONTROL.RDTAU")),
    )
    energy["EMIN"].set_info("Absolute lower energy in Ry; RWF ignores relative eV bounds")
    energy["EMAX"].set_info("Absolute upper energy in Ry")
    energy.validators += (_validate_energy,)
    conditional_energy_parameters(energy, Or(rwf, dos))
    return InputParametersDefinition(
        "tutorial",
        [
            CONTROL("TUTORIAL"),
            mode,
            tau,
            energy,
            SITES(),
            STRCONST(),
            CPA(),
            scf,
            task_section,
        ],
        info="Educational and diagnostic KKR calculations selected by TASK.TUT-TASK. "
             "All branches use native kkrgen startup and require a potential file.",
        description="POT-DECOMP requires ASA with XC=VBH/MJW/VWN. POT-XC compares VBH/MJW/VWN/PBE on the same density, "
                    "without separate SCF runs. CORE-ALL uses only type 1 and forces B=0. RWF uses scalar-relativistic "
                    "wave functions and absolute Ry bounds. DOS-CLU requires explicit TAU cluster geometry; DOS-BULK "
                    "and GEN retain the supplied TAU settings."
    )
