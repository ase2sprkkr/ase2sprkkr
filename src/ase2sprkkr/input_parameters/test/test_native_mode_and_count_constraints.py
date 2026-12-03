"""Native mode constraints and bounded integer options across task definitions."""

import pytest
from ..input_parameters import InputParameters
from ...common.warnings import DataValidityError, DataValidityErrors, DataValidityWarning


def _parameters(task):
    p = InputParameters.create(task)
    p.CONTROL.POTFIL = {"BONDING": "molecule.pot", "PHAGEN": "Cu.pot",
                        "TORQUE": "rotated.pot"}.get(task, "Fe.pot")
    if task in ("COMPTON", "POSANI"):
        p.TASK.PNMAX.set(3.0)
    elif task in ("POSANIPREP", "POSANITAU"):
        p.ENERGY.EMIN.set(-0.1)
    return p


@pytest.mark.parametrize("task,section,option,value", [
    (task, "ENERGY", "NE", 0)
    for task in ("BSDOSIJ","PHAGEN","PLOTPRS","TORQUE","FSCAT","PSHIFT","SOCPAR","JXC")
] + [
    ("BONDING","ENERGY","NE",1),
    ("AES","TASK","CL","6S"),
    *((task,"ENERGY","NE",0) for task in ("JALF","JORB","FMAG")),
    ("AES","TASK","NEME",2),
    *(("EKREL","TASK",key,value) for key,value in (("NE",1),("NK",1),("NKDIR",10))),
    *(("PLOT2DPR","TASK",key,0) for key in ("NA","NB")),
    *((task,"TASK",key,value) for task in ("MEPLOT","WFPLOT") for key,value in (("ITSEL",0),("L",-1))),
    ("MEPLOT","TASK","NEPHOT",0), ("MEPLOT","TASK","SEFIN",4),
    *(("TORQUE","TASK",key,[]) for key in ("THETAQ","PHIQ")),
    *((task,"TASK",key,value) for task in ("XAS","XES","XRS")
      for key,value in (("IT",0),("CL","6S"))),
    *((task,"TASK","DIPOL",2) for task in ("XAS","XES")),
    ("XRS","TASK","NE3",0), ("XRS","TASK","TSELECT",3),
    ("XES","ENERGY","NE",1),
    *((task,"TASK","ME","GRV") for task in ("CLXPS","VBPES")),
    *(("PLOT2DPR","TASK",key,[1.,2.]) for key in ("AVEC","BVEC")),
    *(("MECHECK","TASK",key,[0.5]) for key in ("ERYDI","ERYDF")),
    *(("WFPLOT","TASK","MJ",value) for value in (0.5,"0.5","2/2","63/2","1/3")),
    *((task,"TASK","CL","6S") for task in ("APS","NRAES")),
    ("DOS","ENERGY","NE",[0]),
    *(("GILBERT","TASK",key,0) for key in ("NTMP","NVIBRA","NFTET","NFPHI")),
    *((task,"TASK",key,value) for task in ("COMPTON","POSANI")
      for key,value in [("NPMAX",1),("NPMAX",10001),("MEMODE",3),("NPN",0),("USE_PEQUIV",3)]),
    ("COMPTON","ENERGY","NE",[0,50]), ("POSANI","ENERGY","NE",[0]),
])
def test_invalid_native_option(task, section, option, value):
    p = _parameters(task)
    with pytest.raises((DataValidityError, DataValidityErrors) if task in ("COMPTON", "POSANI") else DataValidityError,
                       match="TASK.CL" if task in ("APS", "NRAES") else None):
        p[section][option].set(value)


# Keep per-task declarations explicit: sharing a validator does not prove that
# each native task selects it.
@pytest.mark.parametrize("task,option,value,message", [
    *(("OPTABS", *case) for case in [
        ("TASK.TEMPEL", 0., "KBT"),
        ("TASK.TEMPEL", 1., "KBT"),
        ("TASK.OMEGA2", 0., "OMEGA2"),
        ("TASK.OMEGA2", float("nan"), "OMEGA2"),
        ("TASK.OMEGA1", 1., "OMEGA1"),
        ("TASK.NOMEGA", 3, "overflow"),
        ("TASK.NEB", 2, None),
        ("SCF.FULLPOT", True, "FULLPOT"),
        ("MODE.MODE", "SREL", "FREL"),
        ("ENERGY.GRID", [3], "initialization"),
        ("ENERGY.ImE", 0., "ImE"),
    ]),
    *(("SIGMA", *case) for case in [
        ("TASK.SIGSPROJ", [2, 1], "first"),
        ("TASK.SIGSPROJ", [1, 1], "duplicates"),
        ("TASK.SIGSPROJ", [1, 17], None),
        ("ENERGY.NE", [30], "GRID=5"),
        ("ENERGY.GRID", [5], "GRID=5"),
        ("ENERGY.SPLITSS", True, "SPLITSS"),
        ("ENERGY.ImE", 0., "ImE"),
        ("ENERGY.ImE", float("nan"), "ImE"),
        ("SCF.FULLPOT", True, "ASA"),
        ("MODE.MODE", "SREL", "FREL"),
        ("TAU.BZINT", "TETRA", "POINTS"),
    ]),
    *(("ARPES", *case, None) for case in [
        ("SPEC_EL.NT", 0), ("SPEC_EL.NP", -1),
        ("SPEC_EL.NK1", 0), ("SPEC_STR.N_LAYER", 0),
        ("SPEC_STR.NLAT_G_VEC", -1), ("SPEC_STR.N_LAYDBL", [1]),
        ("ENERGY.EWORK_EV", -1.), ("ENERGY.IMV_INI_EV", float("nan")),
        ("SPEC_PH.EPHOT", 0.), ("TASK.INPVER", 2),
    ]),
    *(("BSFKK", *case, None) for case in [
        ("TASK.NK1", 1), ("TASK.NK2", 1),
        ("TASK.K2", [float("nan"), 1., 0.]),
        ("ENERGY.NE", [0]),
    ]),
    *(("SCF", *case, None) for case in [
        ("SCF.ALG", "PULAY"), ("SCF.NITER", 0),
        ("SCF.ISTBRY", 0), ("SCF.ITDEPT", 2), ("SCF.ITDEPT", 41),
        ("SCF.MIX", float("nan")), ("SCF.TOL", 0.),
        ("SCF.EFGUESS", float("inf")), ("ENERGY.NE", [0]),
    ]),
    *(("CHIXAS", *case) for case in [
        ("TASK.ITXRAY", 2, "type count"),
        ("TASK.CHIVV", [1., 2.], "same contiguous"),
        ("TASK.NEF", [[1.], [2.]], "same contiguous"),
        ("TASK.NEF", [[-1.]], "nonnegative"),
        ("TASK.CHISPN", [float("nan")], "finite"),
        ("ENERGY.NE", [1], None),
        ("ENERGY.GRID", [5], "spectral mesh"),
        ("ENERGY.ImE", 0., "ImE"),
        ("SCF.FULLPOT", True, "FULLPOT"),
        ("MODE.MODE", "SREL", "FREL"),
    ]),
    *((task, *case) for task in ("CHI", "CHILANDAU") for case in [
        ("MODE.MODE", "SREL", "FREL"),
        ("SCF.FULLPOT", True, "FULLPOT"),
        ("TAU.BZINT", "TETRA", "POINTS"),
        ("ENERGY.GRID", [3], "GRID=5"),
        ("ENERGY.SPLITSS", True, "GRID=5"),
        ("ENERGY.NE", [0], None),
    ]),
    ("CHI", "MODE.OP", "DMFT", "OP=NONE"),
    ("CHI", "MODE.NCHIITER", 2, None),
    ("CHILANDAU", "TASK.CLURAD", -1., "CLURAD"),
    ("CHILANDAU", "TASK.CLURAD", float("nan"), "CLURAD"),
    *((task, option, value, None)
    for tasks, option, value in [
        (("AIPES","CLPES","SPLEED"), "SPEC_EL.NT", 2),
        (("AIPES","CLPES","SPLEED"), "ENERGY.EWORK_EV", -1.),
        (("AIPES","BAND"), "ENERGY.SPLITSS", True),
        (("AIPES","BAND"), "ENERGY.NE", [0]),
        (("AIPES","SPLEED"), "SPEC_EL.K1", [1.,0.]),
        (("AIPES",), "SPEC_EL.NP", 0),
        (("AIPES",), "SPEC_EL.THETA", [0.,45.]),
        (("AIPES",), "ENERGY.IMV_FIN_EV", float("nan")),
        (("AIPES",), "SPEC_PH.EPHOT", 0.),
        (("BAND",), "SPEC_BAND.EIG_IME", 0.),
        (("BAND",), "SPEC_BAND.EIG_IME", float("nan")),
        (("BAND",), "SPEC_BAND.NEIGMAX", 0),
        (("BAND",), "SPEC_EL.NK1", 0),
        (("BAND",), "SPEC_EL.K3", [1.,0.]),
        (("BAND",), "ENERGY.IMV_INI_EV", -1.),
        (("CLPES",), "SPEC_CL.CL", "1P"),
        (("CLPES",), "SPEC_CL.IT", 0),
        (("CLPES",), "SPEC_PH.NPOL", 0),
        (("CLPES",), "SPEC_PH.NPOL", 3),
        (("SPLEED",), "ENERGY.EMINEV", -1.),
        (("SPLEED",), "ENERGY.EMAXEV", 5.),
        (("SPLEED",), "ENERGY.EMIN", 1.),
        (("SPLEED",), "ENERGY.NE", [1]),
        (("SPLEED",), "SPEC_EL.THETA", [40.,50.]),
        (("SPLEED",), "SPEC_EL.POL0", [0,0,1]),
    ] for task in tasks
    ),
    ("CLPES", "SPEC_CL.IE_ICST", 7, "state count"),
    *(("TDOBS", option, value, None) for option, value in [("ENERGY.NE", [0]), ("ENERGY.NE", [1]), ("ENERGY.ImE", -1.), ("ENERGY.EMIN", float("nan"))]),
])
def test_native_input_domain(task, option, value, message):
    p = InputParameters.create(task)
    p.CONTROL.POTFIL = "Fe.pot"
    if task == "BSFKK":
        p.TASK.NK1.set(10)
        p.TASK.NK2.set(10)
        p.TASK.K1.set([1., 0., 0.])
        p.TASK.K2.set([0., 1., 0.])
    elif task == "CLPES" and option == "SPEC_CL.IE_ICST":
        p.ENERGY.NE.set([1])
    elif task == "CHIXAS":
        p.TASK.NEF.set([[1., 2., 3.]])
        p.TASK.CHISPN.set([1.])
        p.TASK.CHIVV.set([0.2])
    with pytest.raises((DataValidityError, DataValidityErrors, ValueError), match=message):
        p.set({option: value})
        p.validate("save")


@pytest.mark.parametrize("task,section,option,value,message", [
    *((task, "MODE", "OP", method, "does not support MODE.OP" if task == "WFPLOT" else "does not support")
      for task in ("AES", "CLXPS", "PLOT2DPR", "PLOTPRS", "T1", "MECHECK", "WFPLOT",
                   "APS", "NRAES", "FSCAT", "PSHIFT", "SOCPAR")
      for method in ("DMFT", "LDA+U")),
    *((task, "MODE", "MODE", mode, message)
      for tasks, modes, message in [
        (("AES","CLXPS","VBPES","MECHECK"), ("NREL","SREL","SP-SREL"), "IREL=3"),
        (("STONER",), ("NREL","SREL","SP-SREL"), "WAVFUN_READ_REL"),
        (("T1",), ("NREL","SREL"), "not available"),
        (("JALF","JORB"), ("NREL","SREL","SP-SREL"), "use FREL"),
    ] for task in tasks for mode in modes),

    *(("BONDING", s, n, v, None) for s, n, v in [
        ("TAU", "BZINT", "POINTS"), ("TAU", "MOL", False),
        ("MODE", "MODE", "NREL"), ("MODE", "MODE", "SREL"), ("MODE", "MODE", "SP-SREL"),
        ("ENERGY", "SPLITSS", True), ("ENERGY", "GRID", [3, 5]), ("ENERGY", "NE", [300, 30]),
    ]),
    *(("BSDOSIJ", s, n, v, None) for s, n, v in [
        ("ENERGY", "GRID", 5), ("ENERGY", "GRID", [3, 5]),
        ("ENERGY", "NE", [30, 10]), ("ENERGY", "SPLITSS", True),
        ("MODE", "MODE", "NREL"), ("MODE", "MODE", "SREL"),
        ("MODE", "MODE", "SP-SREL"), ("CONTROL", "NONMAG", True),
        ("TAU", "BZINT", "WEYL"),
    ]),
    *(("PHAGEN", s, n, v, None) for s, n, v in [
        ("SCF", "FULLPOT", True), ("SCF", "VXC", "PBE"), ("SCF", "VXC", "PW92"),
        ("MODE", "OP", "DMFT"), ("MODE", "OP", "LDA+U"),
        ("ENERGY", "SPLITSS", True), ("ENERGY", "GRID", [5, 3]), ("ENERGY", "NE", [32, 10]),
    ]),
    *(("STONER", "ENERGY", n, v, None) for n, v in [
        ("GRID", 3), ("NE", 2), ("ImE", .01), ("SPLITSS", True), ("EMIN", -.2), ("EMAXEV", 1.),
    ]),
    *((task, "ENERGY", n, v, None) for task, grid, ne in [
        ("JALF", [5, 3], [30, 10]), ("JORB", [5, 3], [30, 10]),
        ("FMAG", [5, 3], [30, 10]), ("TORQUE", [8, 3], [36, 10]),
    ] for n, v in [("SPLITSS", True), ("GRID", grid), ("NE", ne)]),
    *((task, section, key, value, None) for task in ("XAS","XES","XRS")
      for section,key,value in [("MODE","MODE","NREL"),("MODE","MODE","SREL"),
                               ("MODE","MODE","SP-SREL"),("ENERGY","SPLITSS",True),("TASK","CL","1P")]),
    *((task, "ENERGY", key, value, None) for task, grid, ne in [
        ("XAS",[6,3],[180,30]), ("XES",[3,5],[300,30]), ("XRS",[6,3],[180,30]),
    ] for key,value in [("GRID",grid),("NE",ne)]),
    ("XAS","TASK","FRAMEGAM",float("inf"),None),
    *((task,"TASK","TAUCORE",[-.1],None) for task in ("XES","XRS")),
    *(("XRS","TASK","EMAX3",value,None) for value in (4.,float("inf"))),
    ("TORQUE","TASK","THETAQ",[float("nan")],None),
    ("TORQUE","TASK","PHIQ",[float("inf")],None),
    *(pytest.param(task,section,key,value,None,
                   marks=pytest.mark.filterwarnings("ignore::ase2sprkkr.common.warnings.DataValidityWarning"))
      for task in ("POSANIPREP","POSANITAU") for section,key,value in [
        ("MODE","MODE","SREL"),("MODE","MODE","SP-SREL"),("MODE","MODE","NREL"),
        ("SCF","FULLPOT",True),("ENERGY","EMINEV",1.),("TAU","BZINT","CLUSTER"),
      ]),
    *(pytest.param(task,"ENERGY",key,value,None,
                   marks=pytest.mark.filterwarnings("ignore::ase2sprkkr.common.warnings.DataValidityWarning"))
      for task,key,value in [("POSANIPREP","GRID",[5]),("POSANIPREP","NE",[2]),
                             ("POSANITAU","GRID",[0]),("POSANITAU","NE",[30,30]),
                             ("POSANITAU","EMAXEV",1.)]),

    ("AES", "ENERGY", "NE", 2, "three TAU energies"),
    ("AES", "TASK", "CL", "4F", "STRME"),
    ("T1", "CONTROL", "PRINT", 0, "NN/MM"),
    ("T1", "CONTROL", "RUNELOOP", False, "initialize TAUT"),
    ("T1", "SITES", "NL", 6, "10 kappa labels"),
    ("EKREL", "TASK", "EMAX", 0.0, "EMIN < TASK.EMAX"),
    ("EKREL", "TASK", "NKDIR", 1, "requires both"),
    ("CLXPS", "TASK", "ANGRES", True, "complete geometry"),
    ("VBPES", "TASK", "GEOMETRY", 3, "Custom geometry"),
    ("PLOT2DPR", "TASK", "BVEC", [0., .001, 0.], "rounds to zero"),
    *((task, "TASK", "SHFT", True, "odd") for task in ("COMPTON", "POSANI")),
    *((task, "ENERGY", "GRID", grid, "GRID=5")
      for task, grid in (("COMPTON", [3,5]), ("POSANI", [3]))),
    *((task, "TAU", "BZINT", "CLUSTER", "POINTS") for task in ("COMPTON", "POSANI")),
    *((task, "SITES", "NL", nl, message) for task, nl, message in
      (("FSCAT", 1, "CALC_CHPLM"), ("SOCPAR", 1, "SOCPAR"), ("SOCPAR", 52, "SOCPAR"))),
    *((task, "SITES", "NL", [2], message) for task, message in
      (("STONER", "d channel"), ("JALF", "three channels"))),
    *((task, "TASK", "CL", "1P", "l < n") for task in ("AES", "APS", "NRAES")),
    *((task, "ENERGY", "NE", 1, "two DOS energies") for task in ("APS", "NRAES")),
    *(("JXC","ENERGY",key,value,"one GRID=5") for key,value in
      [("GRID",3),("GRID",[5,3]),("NE",[32,10]),("SPLITSS",True)]),
    *(("JXC","TAU","BZINT",value,"BZINT=POINTS") for value in ("WEYL","CLUSTER")),
    ("JXC","TASK","JXC",False,"At least one of TASK.JXC or TASK.DMI"),
    *(("VBPES","TASK",key,[0.,0.,0.],"nonzero") for key in ("QVEC","QVECPH","NSPIN")),
    ("CLXPS","TASK","ANGQ1",[0.,0.],"requires ANGQ1"),
    ("DOS","ENERGY","ImE",-0.01,"nonnegative"),
    *(("GILBERT","MODE","MODE",mode,"FREL") for mode in ("NREL","SREL","SP-SREL")),
    ("GILBERT","CONTROL","NONMAG",True,"FREL"),
    ("GILBERT","ENERGY","GRID",[3],"GRID=0"),
    ("ARPES","SPEC_EL","K3",[1.,0.],"does not read"),
    *((task,"MODE","MODE",mode,"FREL") for task in ("COMPTON","POSANI") for mode in ("NREL","SREL","SP-SREL")),
    *((task,section,"SPLITSS",task=="POSANI","SPLITSS")
      for task in ("COMPTON","POSANI") for section in ("ENERGY","TASK")),
    ("POSANI","CONTROL","RDTAU",False,"RDTAU"),
    *(pytest.param("JXC",section,key,value,"magnetic|magnetic calculation",
                    marks=pytest.mark.filterwarnings("ignore::ase2sprkkr.common.warnings.DataValidityWarning"))
      for section,key,value in (("MODE","MODE","NREL"),("MODE","MODE","SREL"),("CONTROL","NONMAG",True))),
    *(pytest.param("DMI","MODE","MODE",mode,"magnetic FREL",
                    marks=pytest.mark.filterwarnings("ignore::ase2sprkkr.common.warnings.DataValidityWarning"))
      for mode in ("NREL","SREL","SP-SREL")),
])
@pytest.mark.filterwarnings("ignore:^MECHECK BAND uses TASK.ERYDI:ase2sprkkr.common.warnings.DataValidityWarning")
def test_native_save_diagnostic(task, section, option, value, message):
    p = _parameters(task)
    p[section][option].set(value)
    errors = (DataValidityError, DataValidityErrors) if task in ("ARPES","COMPTON","POSANI","POSANIPREP","POSANITAU") else DataValidityError
    with pytest.raises(errors, match=message):
        p.validate("save")



@pytest.mark.parametrize("task,section,option,value,message", [
    *((task,"ENERGY","GRID",3,"GRID=5") for task in ("JALF","JORB","FMAG")),
    *(("FMAG","MODE","MODE",mode,"divide by zero") for mode in ("NREL","SREL")),
    *((task,"MODE","MODE","SP-SREL","forces IREL") for task in ("APS","NRAES")),
    ("APS","TASK","GAMMA",0.,"disables"),
    ("CLXPS","TASK","ImE",0.,"replaces near-zero"),
    *((task,"TASK","ME","NAB","forces DIPOL") for task in ("XAS","XES")),
    ("PLOTPRS","TASK","HFF",True,"hyperfine"),
    ("PLOTPRS","ENERGY","NE",30,"radial data"),
    ("MEPLOT","MODE","MODE","NREL","relativistic kappa"),
    ("PLOT2DPR","TASK","BVEC",[1.,2.,0.],"orthogonalizes"),
    ("DOS","ENERGY","ImE",0.,"real axis"),
    ("WFPLOT","MODE","MODE","NREL","forces fully relativistic"),
    ("WFPLOT","ENERGY","NE",3,"only the first energy point"),
    *((task, "MODE", "MODE", mode, message)
      for task, message in (("FSCAT", "kappa/spin"), ("SOCPAR", "relativistic wave-function"))
      for mode in ("NREL", "SREL", "SP-SREL")),
    ("PSHIFT", "MODE", "SOC", .5, "without SOCTL"),
    ("SOCPAR", "MODE", "SOC", .5, "SOCTL=1e-3"),
    ("FSCAT", "SITES", "NL", [2,3], "global maximum"),
    ("PSHIFT", "SITES", "NL", 6, "invalid legends"),
    *(pytest.param("MECHECK","TASK",key,value,message,
                   marks=pytest.mark.filterwarnings("ignore:^MECHECK BAND uses TASK.ERYDI:ase2sprkkr.common.warnings.DataValidityWarning"))
      for key,value,message in [("ERYDI",[0.,0.],"magnitude"), ("ERYDF",[0.,0.],"magnitude"),
                               *(("NMEFORM",v,"overwrites") for v in (1,2,3))]),
    pytest.param("MECHECK","ENERGY","NE",10,"ENERGY does not select",
                 marks=pytest.mark.filterwarnings("ignore:^MECHECK BAND uses TASK.ERYDI:ase2sprkkr.common.warnings.DataValidityWarning")),
    ("XAS", None, None, {"TASK.NONDIPE2": True, "TASK.NONDIPM1": True}, "takes precedence"),
    ("T1", None, None, {"ENERGY.GRID": 1, "ENERGY.NE": 20}, "overwritten"),
    ("VBPES", None, None, {"TASK.USETFIN": True, "TASK.USETAUNN": True}, "disables USETAUNN"),
    ("PSHIFT", None, None, {"SITES.NL": [2,3], "MODE.MODE": "SP-SREL"}, "uninitialized"),
])
def test_native_save_warning(task, section, option, value, message):
    p = _parameters(task)
    if section is None:
        p.set(value)
    else:
        p[section][option].set(value)
    with pytest.warns(DataValidityWarning, match=message):
        p.validate("save")



@pytest.mark.parametrize("task, values", [
    *(("PHAGEN", {"MODE.MODE": mode}) for mode in ("NREL", "SREL")),
    ("SIGMA", {"CONTROL.NONMAG": True, "TASK.SIGSPROJ": [9]}),
    *((task, {"CONTROL.NONMAG": True}) for task in ("CHI", "CHILANDAU")),
    ("VBPES", {"TASK.GEOMETRY": 4, "TASK.QVECPH": [1.,0.,1.]}),
    ("JALF", {"SITES.NL": [3]}),
    *(("SOCPAR", {"SITES.NL": nl}) for nl in (2,3,4)),
])
def test_native_accepted_options(task, values):
    p = _parameters(task)
    p.set(values)
    p.validate("save")


@pytest.mark.parametrize("task,values,message", [
    ("SCF", {"ENERGY.GRID": [3], "ENERGY.NE": [1]}, "NE>=2"),
    ("EKREL", {"TASK.NKDIR": 1, "TASK.KA1": [0.,0.,0.], "TASK.KE1": [0.,0.,0.]}, "nonzero segment"),
    ("EKREL", {"TASK.F-SURF": True, "TASK.ESLICE": 2.}, "ESLICE"),
    ("CLXPS", {"TASK.CL": "4F", "ENERGY.NE": 6}, "4.l.2"),
    ("CLXPS", {"TASK.CL": "1P", "ENERGY.NE": 18}, "l < n"),
    ("VBPES", {"TASK.GEOMETRY": 3, "TASK.TETPH": 45.}, "requires PHIPH"),
    ("POSANI", {"TASK.MD2D": True, "TASK.SQQ_RESOLVED": True}, "not implemented"),
    *((task, {"TASK." + key: value for key,value in values.items()}, None)
      for task in ("COMPTON","POSANI") for values in [
        dict(PNVEC=[0.,0.,0.]), dict(PPVEC1=[1.,0.,0.]),
        dict(PNVEC=[0.,0.,1.], PPVEC1=[1.,0.,1.]), dict(PNVEC=[0.,0.,1.], PPVEC2=[0.,1.,0.]),
      ]),
    ("CLXPS", {"TASK.ANGQ2": [0.,0.], "TASK.ANGE2": [90.,0.], "TASK.ANGK2": [45.,0.]}, "consecutive"),
    *(("PLOT2DPR", {"TASK.AVEC": a, "TASK.BVEC": b}, "nonzero, nonparallel")
      for a,b in [([0.,0.,0.],[0.,1.,0.]), ([1.,0.,0.],[2.,0.,0.]), ([1.,0.,0.],[0.,0.,0.])]),
    *(("MEPLOT", {"ENERGY.NE": 1, "TASK.NEPHOT": 5, **bounds}, message)
      for bounds,message in [({"TASK.EPHOTMIN": 10.}, "requires both"),
                             ({"TASK.EPHOTMAX": 100.}, "requires both"),
                             ({"TASK.EPHOTMIN": 100., "TASK.EPHOTMAX": 10.}, "must be >=")]),
    *(("MEPLOT", bounds, "require NEPHOT>1") for bounds in [
        {"TASK.EPHOTMIN": 10.}, {"TASK.EPHOTMAX": 100.},
    ]),
])
def test_native_option_combination_rejected(task, values, message):
    p = _parameters(task)
    p.set(values)
    errors = (DataValidityError, DataValidityErrors) if task in ("SCF","COMPTON","POSANI") else DataValidityError
    with pytest.raises(errors, match=message):
        p.validate("save")
