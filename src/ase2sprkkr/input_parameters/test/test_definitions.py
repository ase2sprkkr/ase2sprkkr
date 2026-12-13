import os
import pickle
import re
import tempfile

import numpy as np
import pyparsing as pp
import pytest
from ..task_file import TaskFile

from ...common.configuration_transaction import ConfigurationTransaction
from ...common.warnings import DataValidityError, DataValidityErrors, DataValidityWarning, catch_warnings_of
from ..input_parameters import InputParameters
from ..task_definition import TaskDefinition


# Expected native defaults and omission rules, checked during the universal
# input roundtrip rather than serializing each task again in a separate test.
# (MPI, option values, omitted TASK keys, absent input fragments, present fragments)
_NATIVE_DEFAULTS = {
    "SCF": (True, {"ENERGY.EMIN": -.2, "SCF.NITER": 200, "SCF.MIX": .2, "SCF.TOL": 1e-5,
                   "SCF.ITDEPT": 40, "SCF.ALG": "BROYDEN2", "ENERGY.GRID": ["5"]}, "", (), ()),
    "ARPES": (False, {"ENERGY.EWORK_EV": 4.2, "SPEC_STR.N_LAYDBL": [10, 10],
                      "ENERGY.EMINEV": -8., "ENERGY.EMAXEV": 5., "ENERGY.NE": [300],
                      "ENERGY.IMV_INI_EV": .05, "ENERGY.IMV_FIN_EV": 2., "SPEC_PH.EPHOT": 25.,
                      "SPEC_EL.THETA": [0., 0.], "SPEC_EL.PHI": [0., 0.], "SPEC_EL.SPOL": 2,
                      "SPEC_EL.NT": 1, "SPEC_EL.NP": 1}, "", (), ()),
    "DOS": (True, {"ENERGY.EMIN": -.2, "ENERGY.EMAX": 1., "ENERGY.GRID": ["3"], "ENERGY.NE": [300]}, "", (),
            ("GRID={3}", "NE={300}", "EMAX=1.0", "ImE=0.01")),
    "GILBERT": (True, {}, "SETFLUCT", ("EMIN=", "EMAX=", "SETFLUCT"),
                ("GRID={0}", "NE={1}", "GILBERT")),
    **{name: (True, {"TASK.JXC": name == "JXC", "TASK.DMI": name == "DMI",
                     "TAU.BZINT": "POINTS", "ENERGY.NE": [30], "ENERGY.GRID": ["5"],
                     "ENERGY.ImE": .01},
               "QREPONLY", ("EMAX=", "QREPONLY", "\n\t" + ("DMI" if name == "JXC" else "JXC") + "\n"),
               ("\n\t" + name + "\n", "NE={30}", "ImE=0.01", "CLURAD=2.2"))
       for name in ("JXC", "DMI")},
    **{name: (False, {"MODE.MODE": "SREL", "TASK.CL": "2P",
                      **({"TASK.GAMMA": None} if name == "APS" else {})},
               "IT CL" + (" GAMMA" if name == "APS" else ""), (), ())
       for name in ("APS", "NRAES")},
    **{name: (name == "FMAG", {"ENERGY.GRID": ["5"], "ENERGY.NE": [30]}, "",
               ("EMAX=",), ("TASK\n\t" + name,))
       for name in ("JALF", "JORB", "FMAG")},
    "CHI": (False, {"ENERGY.GRID": ["5"], "ENERGY.NE": [30], "MODE.NCHIITER": 1},
            "NOSYMCHI", ("EMAX=", "FULLPOT", "NOSYMCHI"), ("NCHIITER=1",)),
    "CHILANDAU": (False, {"ENERGY.GRID": ["5"], "ENERGY.NE": [30]}, "",
                  ("EMAX=", "FULLPOT", "QREPONLY"), ("CLURAD=2.2",)),
    "OPTABS": (False, {"TASK.NEB": 30, "TASK.NOMEGA": 100, "TASK.TEMPEL": 300,
                        "TASK.NKT": 6, "ENERGY.GRID": ["0"], "ENERGY.NE": [1]},
               "", ("EMIN=", "EMAX="), ("OMEGA1=0.0",)),
    "SIGMA": (False, {"ENERGY.GRID": ["0"], "ENERGY.NE": [1]}, "",
              ("EMAX=", "SIGSPROJ", "SP_NO_ALPHA", "FULLPOT"), ()),
    "AIPES": (False, {"ENERGY.EMINEV": -8, "ENERGY.EMAXEV": 0, "ENERGY.NE": [300],
                      "ENERGY.IMV_INI_EV": .05, "ENERGY.IMV_FIN_EV": 2., "SPEC_PH.EPHOT": 25,
                      "SPEC_EL.THETA": [0., 0.], "SPEC_EL.PHI": [0., 0.], "SPEC_EL.SPOL": 2,
                      "SPEC_EL.NT": 1, "SPEC_EL.NP": 1}, "", ("CRYS_VEC\n",), ()),
    "BAND": (False, {"ENERGY.EMINEV": -8., "ENERGY.EMAXEV": 5., "ENERGY.NE": [300],
                     "ENERGY.IMV_INI_EV": 0, "ENERGY.IMV_FIN_EV": 0, "SPEC_EL.NK1": 1,
                     "SPEC_PH.EPHOT": 25., "SPEC_EL.THETA": [0., 0.], "SPEC_EL.PHI": [0., 0.],
                     "SPEC_EL.SPOL": 2, "SPEC_EL.NT": 1, "SPEC_EL.NP": 1,
                     "SPEC_BAND.EIG_IME": .01, "SPEC_BAND.NEIGMAX": 100000},
             "", ("CALC_TRANS_PROB",), ("EIG_IME=0.01",)),
    "CLPES": (False, {"SPEC_CL.CL": "2P", "SPEC_CL.IT": 1,
                      "ENERGY.EMINEV": -8., "ENERGY.EMAXEV": 5., "ENERGY.NE": [300],
                      "ENERGY.IMV_INI_EV": .05, "ENERGY.IMV_FIN_EV": 2., "SPEC_PH.EPHOT": 1000.,
                      "SPEC_EL.THETA": [0., 0.], "SPEC_EL.PHI": [0., 0.], "SPEC_EL.SPOL": 2,
                      "SPEC_EL.NT": 1, "SPEC_EL.NP": 1}, "", (), ()),
    "SPLEED": (False, {"ENERGY.EMINEV": 11, "ENERGY.EMAXEV": 60, "ENERGY.NE": [200],
                       "ENERGY.IMV_INI_EV": .2, "ENERGY.IMV_FIN_EV": .2,
                       "SPEC_EL.THETA": [45., 45.], "SPEC_EL.PHI": [270., 270.],
                       "SPEC_EL.SPOL": 1, "SPEC_EL.NT": 1, "SPEC_EL.NP": 1,
                       "SPEC_STR.N_LAYER": 1}, "", ("SPEC_PH", "EMIN="), ()),
    "XAS": (False, {"ENERGY.EMAX": 4., "ENERGY.EMAXEV": None}, "",
            ("FRAMETET=", "OUTPUT="), ("EMAX=4.0",)),
    "XES": (False, {}, "", ("EMAX=", "POLOBS=", "DIPOL="), ()),
    "XRS": (False, {"TASK.NE3": 40, "TASK.EMAX3": 8., "TASK.TSELECT": 0},
            "NE3", ("EMIN=", "NE3="), ("EMAX=4.0",)),
    "AES": (False, {"TASK.NEME": 10, "TASK.CL": "2P"}, "NEME IT CL", ("EMAX=",), ()),
    "BONDING": (False, {"TAU.MOL": True, "TAU.BZINT": "CLUSTER", "TAU.NSHLCLU": 0},
                "", (), ("EMAX=1.0", "MOL", "NSHLCLU=0")),
    "BSDOSIJ": (True, {"ENERGY.GRID": ["3"], "TAU.BZINT": "POINTS"}, "", ("EMAX=",), ()),
    "CLXPS": (False, {"TASK.CL": "2P", "TASK.EPHOT": 1253.6, "TASK.ImE": .01,
                      "ENERGY.NE": [18]}, "ME IT CL EPHOT ImE", (), ()),
    "EKREL": (True, {"TASK.NK": 1000, "TASK.NE": 501, "TASK.EMIN": .01, "TASK.EMAX": 1,
                     "TASK.ESLICE": None, "TASK.NKDIR": 0}, "NK NE EMIN EMAX ESLICE KPATH NKDIR", (), ()),
    **{name: (False, {"ENERGY.GRID": ["1"], "ENERGY.NE": [300], "ENERGY.ImE": 0,
                      "SITES.NL": None, "ENERGY.EMAX": 1.0 if name == "PSHIFT" else None,
                      **({"ENERGY.EMIN": -.2} if name == "PSHIFT" else {})}, "",
               () if name == "PSHIFT" else ("\tEMAX=",),
               ("\tGRID={1}", "\tNE={300}") + (("\tEMAX=1.0",) if name == "PSHIFT" else ()))
       for name in ("FSCAT", "PSHIFT", "SOCPAR")},
    "PHAGEN": (False, {"SCF.VXC": "VWN", "ENERGY.NE": [32]}, "", (), ("PHAGEN",)),
    "PLOT2DPR": (False, {"TASK.AVEC": [2.,0.,0.], "TASK.BVEC": [0,2,0],
                         "TASK.DVEC": [0.,0.,0.], "TASK.NA": 50, "TASK.NB": None,
                         "ENERGY.NE": [1]}, "AVEC BVEC DVEC NA NB", (), ()),
    "PLOTPRS": (False, {"ENERGY.NE": [1], "ENERGY.GRID": ["1"], "ENERGY.EMAX": None,
                        "SITES.NL": None}, "", ("\tEMAX=",), ("\tNE={1}",)),
    "STONER": (False, {"ENERGY.GRID": ["0"], "ENERGY.NE": [1], "ENERGY.ImE": 0},
               "", ("EMIN=", "EMAX="), ()),
    "T1": (False, {"CONTROL.PRINT": 1, "CONTROL.RUNELOOP": True, "ENERGY.ImE": 0,
                   "ENERGY.NE": [1], "SITES.NL": None}, "", ("\tEMIN=", "\tEMAX="),
           ("\tPRINT=1", "\tRUNELOOP")),
    "TORQUE": (True, {"ENERGY.GRID": ["8"], "ENERGY.NE": [36], "TASK.THETAQ": [90.]}, "", (), ()),
    "VBPES": (False, {"TASK.EPHOT": 1253.6, "TASK.MODE": 2, "TASK.ImEFIN": None,
                      "TASK.NSPIN": None}, "EPHOT", ("ImEFIN=", "EMAX="), ()),
    "MEPLOT": (False, {"TASK.ITSEL": 1, "TASK.NEPHOT": 1, "TASK.INITIALSTATE": "BAND",
                       "TASK.L": None, "TASK.EPHOT": 100., "TASK.CL": "2P", "TASK.SEFIN": 0,
                       "ENERGY.EMAX": None, "ENERGY.NE": [300], "ENERGY.GRID": ["3"],
                       "ENERGY.ImE": .01, "SITES.NL": None},
               "ITSEL INITIALSTATE IPRINT L CL NONMAG SEFIN EPHOT NEPHOT EPHOTMIN EPHOTMAX",
               ("\tEMAX=",), ("TASK\n\tMEPLOT",)),
    "MECHECK": (False, {"TASK.ERYDI": [.5,.01], "TASK.ERYDF": [.8,.01],
                        "SITES.NL": None, "ENERGY.EMAX": None},
                "ITSEL PRINT INITIALSTATE CL ERYDI ERYDF NMEFORM", (), ("TASK\n\tMECHECK",)),
    "WFPLOT": (False, {"TASK.STATE": "BAND", "TASK.CL": "2P", "TASK.MJ": "1/2", "TASK.L": None,
                       "ENERGY.NE": [1], "ENERGY.GRID": ["3"], "ENERGY.EMIN": -.2,
                       "ENERGY.EMAX": -.2, "ENERGY.ImE": .01}, "STATE CL MJ L", (),
               ("TASK\n\tWFPLOT", "\tITSEL=1")),
}


def _check_native_defaults(name, ip, text):
    mpi, options, omitted, absent, present = _NATIVE_DEFAULTS[name]
    assert ip.task_definition.mpi == mpi
    executable = ("kkrscf" if name in {"SCF", "PHAGEN"} else
                  "kkrchi" if name in {"GILBERT", "CHI", "CHILANDAU", "OPTABS", "SIGMA"} else
                  "kkrspec" if name in {"ARPES", "AIPES", "BAND", "CLPES", "SPLEED"} else "kkrgen")
    assert ip.task_definition.executable == executable
    if name in {"JXC", "DMI"}:
        assert ip.name == "jxc"
    if name == "XAS":
        assert "MECHECK" not in ip.TASK
    if name == "XRS":
        assert "OUTPUT" not in ip.TASK
    for path, expected in options.items():
        section, option = path.split(".")
        np.testing.assert_equal(ip[section][option](), expected, err_msg=f"{name}.{path}")
    task_text = ip.TASK.to_string()
    assert all(f"\t{key}=" not in task_text for key in omitted.split())
    assert all(fragment not in text for fragment in absent)
    assert all(fragment in text for fragment in present)
    if name == "PHAGEN":
        assert "PHAGEN_CALCTYPE" not in ip.TASK
    if name in {"PLOTPRS", "FSCAT", "PSHIFT", "SOCPAR"}:
        assert task_text.strip() == "TASK\n\t" + name
    if name == "WFPLOT":
        assert re.search(r"\tGRID=\{?3\}?\n", text)
        assert re.search(r"\tNE=\{?1\}?\n", text)


def _check_empty_adsi_roundtrip(ip):
    from io import StringIO

    ip.CONTROL.ADSI = ""
    text = ip.to_string()
    assert "ADSI" not in text
    parsed = ip._definition.read_from_string(text)
    assert parsed.CONTROL.ADSI() == ""
    assert "ADSI" not in parsed.to_string()
    assert pickle.loads(pickle.dumps(parsed)).CONTROL.ADSI() == ""
    ip.CONTROL.ADSI = "OLD"
    ip.read_from_file(StringIO(text))
    assert ip.CONTROL.ADSI() == ""


def _check_absolute_energy_precedence(ip, emin):
    assert ip.ENERGY.EMIN() == emin
    ip.ENERGY.EMINEV = -2.
    assert ip.ENERGY.EMIN() is None
    ip.ENERGY.EMINEV.clear()
    assert ip.ENERGY.EMIN() == emin


class TestDefinitions:
    @staticmethod
    def set_bsfkk_grid(ip):
        ip.TASK.NK1 = 10
        ip.TASK.K1 = [1.0, 0.0, 0.0]
        ip.TASK.NK2 = 10
        ip.TASK.K2 = [0.0, 1.0, 0.0]

    def test_scf_control_options(self):
        ip = InputParameters.create("SCF")

        ip.set_option("DATASET", "changed")
        assert ip.CONTROL.DATASET() == "changed"

        with pytest.raises(KeyError, match="No option with name UNKNOWN_OPTION"):
            ip.set_option("UNKNOWN_OPTION", 1)

        assert ip.CONTROL.ADSI() == "SCF"

        ip.CONTROL.ADSI = "CUSTOM"
        assert ip.CONTROL.ADSI() == "CUSTOM"

        # This test checks ADSI preservation with an intentionally missing POTFIL.
        with pytest.warns(DataValidityError, match="CONTROL.POTFIL"):
            parsed = InputParameters.definition("SCF").read_from_string(ip.to_string())
        assert parsed.CONTROL.ADSI() == "CUSTOM"

        ip.CONTROL.DATASET = "calculation"
        ip.CONTROL.POTFIL = "potential.pot"

        assert ip.CONTROL.SFNFIL() == "calculation.sfn"
        assert "SFNFIL" not in ip.CONTROL.to_string()

        ip.CONTROL.DATASET = "renamed"
        assert ip.CONTROL.SFNFIL() == "renamed.sfn"
        assert "SFNFIL" not in ip.CONTROL.to_string()

        ip.CONTROL.SFNFIL = "custom.sfn"
        assert "SFNFIL=custom.sfn" in ip.CONTROL.to_string()

        option = ip.MODE.SOC
        assert option() == option.default_value
        assert "def" not in option and 2 not in option
        option.set({"def": option.default_value, 2: 0.4})
        assert "def" in option and 2 in option and 3 not in option
        option[2] = None
        assert "def" in option and 2 not in option

    def test_task_file_templates(self, tmp_path):
        parameters = InputParameters.create("BSFEK")
        parameters.CONTROL.DATASET = "Fe"
        task = TaskDefinition(
            "BSF",
            name="CUSTOM",
            input_files=("{dataset}.aux",),
            cache_files=("{dataset}.cache",),
        )
        registry = InputParameters.input_parameters_registry

        assert registry.files_for_task(
            task, parameters, str(tmp_path), "input"
        ) == (TaskFile(str(tmp_path / "Fe.aux")),)
        assert registry.files_for_task(
            task, parameters, str(tmp_path), "cache"
        ) == (TaskFile(str(tmp_path / "Fe.cache")),)

    @pytest.mark.parametrize("name", ["BSFEK", "BSFKK"])
    def test_bsf_native_mode_contract(self, name):
        definition = InputParameters.definition("BSF")
        ip = InputParameters.create(name)
        ek = name == "BSFEK"
        assert ip.requested_task_name == ip.task_name == name
        assert ip.task_definition.output_reader_name == "BSF"
        assert ip.ENERGY.NE()[0] == (200 if ek else 1)
        assert not ip.ENERGY.NE.is_set()
        assert ip.ENERGY.EMAX() == (-1. if ek else .7)
        assert ip.ENERGY.GRID().tolist() == (["3"] if ek else ["0"])
        _check_absolute_energy_precedence(ip, -.2 if ek else .7)
        missing = ("KA_EK", "KE") if ek else ("NK1", "NK2", "K1", "K2")
        issues = ip.validate("setup", report_invalid="ignore")
        assert {("TASK", item) for item in missing} <= {
            path for issue in issues if isinstance(issue, DataValidityError) for path in issue.paths
        }
        if ek:
            ip.TASK.KPATH = 1
        else:
            ip.TASK.set({"NK1": 10, "NK2": 10, "KA": [2., 2., 0.],
                         "K1": [3., 2., 0.], "K2": [2., 3., 0.]})
        ip.CONTROL.POTFIL = "x"
        text = ip.to_string(validate=True)
        assert f"\tNE={{{200 if ek else 1}}}" in text
        if ek:
            assert not any(key in text for key in ("NKDIR=", "KA1=", "KE1="))
        else:
            assert "\n\tKA={2.0,2.0,0.0}" in text and "\n\tKA1=" not in text
        from ..task_definition import TaskMismatchError
        from io import StringIO

        registry = InputParameters.input_parameters_registry
        tasks = InputParameters.task_registry

        parsed = registry.read_for_task(tasks[name], StringIO(text))
        assert parsed.task_name == name
        np.testing.assert_equal(ip.to_dict(), parsed.to_dict())
        assert pickle.loads(pickle.dumps(parsed)).to_string() == parsed.to_string()
        if not ek:
            parsed.TASK.K2.set([4., 2., 0.])
            with pytest.raises(DataValidityError, match="nondegenerate plane") as error:
                parsed.validate("setup")
            assert error.value.paths == (("TASK",),)
            parsed.TASK.KA = None
            parsed.validate("setup")
            parsed.TASK.KA.set_dangerous("invalid")
            dangerous_text = parsed.to_string(validate=True)
            assert "\n\tKA=invalid" in dangerous_text
            assert definition.read_from_string(dangerous_text, allow_dangerous=True).TASK.KA.is_dangerous()

        with pytest.raises(TaskMismatchError):
            registry.read_for_task(tasks["BSFKK" if ek else "BSFEK"], StringIO(text))

        message = "outside the selected variant"
        inactive = ip.TASK["K1" if ek else "KPATH"]
        inactive.set([1., 0., 0.] if ek else 1)
        with pytest.warns(DataValidityWarning, match="is inactive and will not be saved"):
            assert inactive.is_set() and ip.to_string(validate=True) == text
        inactive.clear()
        mixed = (text.replace("\tKPATH=1", "\tKPATH=1\n\tNK1=10") if ek
                 else text.replace("\tNK1=10", "\tNK=300\n\tNK1=10"))
        with pytest.raises(pp.ParseBaseException, match=message):
            definition.read_from_string(mixed)

        if ek:
            for path in (0, 1, 2, 3, 4, 5, 6, 7, 10):
                ip.TASK.KPATH = path
                assert ip.TASK.KPATH() == str(path)
            text = ip.to_string(validate=True)
            assert "\n\tKPATH=10\n" in text
            assert definition.read_from_string(text).TASK.KPATH() == "10"
            for path in (8, "custom"):
                with pytest.raises(DataValidityError):
                    ip.TASK.KPATH = path
                assert ip.TASK.KPATH() == "10"
            # Inactive manual geometry must not invalidate a predefined path.
            ip.TASK.set({"KA": [[0., 0., 0.]] * 10, "KE": [[1., 1., 1.]] * 10})
            with pytest.raises(DataValidityError) as error:
                ip.TASK.KPATH = None
            assert error.value.paths == (("TASK", "NKDIR"),)
            assert ip.TASK.KPATH() == "10"
            ip.TASK["NKDIR"].set(9)
            ip.TASK.KPATH = None
            with pytest.raises(DataValidityError) as error:
                ip.TASK.NKDIR = 10
            assert error.value.paths == (("TASK", "NKDIR"),)
            with pytest.raises(DataValidityError):
                ip.TASK.set(KA=[], KE=[])
            ip.TASK.NKDIR = 2
            ip.TASK.KA[1] = [.25, 0., 0.]
            text = ip.to_string(validate=True)
            assert "\n\tKA1=" in text and "\n\tKE1=" in text
            np.testing.assert_equal(ip.to_dict(), definition.read_from_string(text).to_dict())
        for key in (("NKDIR", "KE1") if ek else ("K1",)):
            omitted = "".join(line for line in text.splitlines(keepends=True)
                              if not line.lstrip().startswith(key + "="))
            message = ("Missing indexed input item KE1" if key == "KE1" else
                       f"Missing non-optional input item TASK.{key}")
            with pytest.raises(pp.ParseBaseException, match=message):
                definition.read_from_string(omitted)
        if ek:
            _check_empty_adsi_roundtrip(ip)

    def test_bsf_ka_alternatives(self):
        ip = InputParameters.definition("BSF").create_object()
        ip.TASK.KA = [0.5, 0., 0.]
        ip.ENERGY.NE = 5
        np.testing.assert_equal(ip.TASK.KA(), [[0.5, 0., 0.]])
        np.testing.assert_equal(ip.TASK.KE(), [[1., 1., 1.]])
        assert not ip.TASK["KA_KK"].is_set()
        ip.TASK.KE[0] = [0., 1., 0.]
        ip.TASK.KA[1] = [0., 1., 0.]
        assert ip.TASK.NKDIR() == 2 and not ip.TASK["KA_KK"].is_set()
        ip.ENERGY.NE = 1
        np.testing.assert_equal(ip.TASK.KA(), [0.5, 0., 0.])
        ip.TASK.KA = [0.25, 0., 0.]
        assert not ip.TASK["KA_EK"].is_set()
        np.testing.assert_equal(ip.TASK["KE"](), [[0., 1., 0.], [1., 1., 1.]])
        with pytest.warns(DataValidityWarning, match="Lengths"):
            ip.ENERGY.NE = 5
        assert not ip.TASK.KA.is_set()
        np.testing.assert_equal(ip.TASK["KA_KK"](), [0.25, 0., 0.])
        ip.TASK.KA = [[0.25, 0., 0.], [0., 1., 0.]]
        assert not ip.TASK["KA_KK"].is_set()
        ip.ENERGY.NE = 1
        ke = [[1., 0., 0.], [0., 1., 0.]]
        ip.set({"TASK.KA_KK": [0.75, 0., 0.], "NE": 5, "TASK.KE": ke})
        np.testing.assert_equal(ip.TASK.KA(), [[0.75, 0., 0.], [0., 1., 0.]])
        np.testing.assert_equal(ip.TASK.KE(), ke)
        ip.TASK.KE.clear()
        assert not ip.TASK.KA.is_set() and not ip.TASK["KA_KK"].is_set()

    def test_bsf_equivalence_preserves_related_length(self):
        ip = InputParameters.create("BSFKK")
        ke = [[1., 1., 1.], [0., 0., 1.]]
        with pytest.warns(DataValidityWarning, match="ENERGY.NE selects BSFEK"), ConfigurationTransaction(ip):
            ip.TASK.KA = [0.5, 0., 0.]
            ip.ENERGY.NE = 5
            ip.TASK.KE[1] = ke[1]
        np.testing.assert_equal(ip.TASK.KA(), [[0.5, 0., 0.], [0., 0., 0.]])
        np.testing.assert_equal(ip.TASK.KE(), ke)

    def test_bsf_equivalence_on_requested_task_change(self):
        ip = InputParameters.create("BSFKK")
        ip.TASK.KA = [0.5, 0., 0.]
        with ConfigurationTransaction(ip) as transaction:
            ip.stage_requested_task(transaction, "BSFEK")
            ip.TASK.KE = [[0., 1., 0.]]
        assert ip.task_name == "BSFEK" and not ip.ENERGY.NE.is_set()
        np.testing.assert_equal(ip.TASK.KA(), [[0.5, 0., 0.]])

    def test_bsf_mode_is_selected_by_ne(self):
        unspecified = InputParameters.definition("BSF").create_object()
        assert unspecified.requested_task_name is None
        with catch_warnings_of(DataValidityWarning) as found:
            unspecified.ENERGY.NE = 2
        assert not found and unspecified.task_name == "BSFEK"

        bsfkk = InputParameters.create("BSFKK")

        # Multiple NE assignments in one edit produce one mismatch warning.
        with pytest.warns(DataValidityWarning, match="ENERGY.NE selects BSFEK") as found:
            with ConfigurationTransaction(bsfkk):
                bsfkk.ENERGY.NE = 2
                bsfkk.ENERGY.NE = 3
        assert len(found) == 1 and bsfkk.task_name == "BSFEK"
        assert bsfkk.requested_task_name == "BSFKK"
        with catch_warnings_of(DataValidityWarning) as found:
            bsfkk.CONTROL.DATASET = "Fe"
            bsfkk.TASK.KPATH = 1
            bsfkk.validate("setup")
            bsfkk.TASK.KPATH.clear()
            bsfkk.ENERGY.NE = 1
        assert not found
        assert bsfkk.task_name == "BSFKK"

        # Clearing NE restores the requested mode without a warning.
        with pytest.warns(DataValidityWarning, match="ENERGY.NE selects BSFEK"):
            bsfkk.ENERGY.NE = 2
        with catch_warnings_of(DataValidityWarning) as found:
            bsfkk.ENERGY.NE.set(None)
        assert not found
        assert bsfkk.task_name == "BSFKK"

        bsfek = InputParameters.create("BSFEK")
        with pytest.warns(DataValidityWarning, match="ENERGY.NE selects BSFKK"):
            bsfek.ENERGY.NE = 1
        assert bsfek.task_name == "BSFKK"
        assert bsfek.requested_task_name == "BSFEK"
        self.set_bsfkk_grid(bsfek)
        with catch_warnings_of(DataValidityWarning) as found:
            bsfek.validate("setup")
        assert not found

    # This test checks default input serialization, not whether incomplete
    # physical defaults are suitable for a production calculation.
    @pytest.mark.filterwarnings("ignore:^CHISPN, CHIVV and numbered NEF arrays are required:ase2sprkkr.common.warnings.DataValidityError")
    @pytest.mark.filterwarnings("ignore:^PNMAX=0 collapses the longitudinal grid:ase2sprkkr.common.warnings.DataValidityWarning")
    @pytest.mark.filterwarnings("ignore:^MECHECK BAND uses TASK.ERYDI:ase2sprkkr.common.warnings.DataValidityWarning")
    @pytest.mark.filterwarnings("ignore:^Choose EMIN for the bottom of the positron band:ase2sprkkr.common.warnings.DataValidityWarning")
    @pytest.mark.filterwarnings("ignore:^Choose integration bounds for the positron band:ase2sprkkr.common.warnings.DataValidityWarning")
    def test_defaults(self, tmp_path):
        registry = InputParameters.input_parameters_registry
        spec_names = {"ARPES", "AIPES", "BAND", "SPLEED", "CLPES"}
        names = InputParameters.task_registry.names()
        canonical = {schema.name.upper() for schema in registry.iter_canonical_values()}
        assert spec_names <= set(names) & canonical & set(registry.names())
        for name in names:
            ip = InputParameters.for_task(name)
            ip.CONTROL.POTFIL = "Fe.pot"
            definition = ip._definition
            task = InputParameters.task_registry[name]
            if name in spec_names:
                assert ip.task_name == ip.requested_task_name == definition.display_name == name
                assert definition is registry[name]
                assert definition._task_definition is task
                assert task.input_parameters_definition_name == name
                assert ip.TASK.TASK() == name and not ip.TASK.TASK.is_set()
                assert ("SPEC_PH" in ip) == (name != "SPLEED")
                with pytest.raises(DataValidityError):
                    ip.TASK.TASK = "ARPES" if name == "SPLEED" else "SPLEED"
                assert ip.TASK.TASK() == name and ip.task_definition_required() is task
            restored = pickle.loads(pickle.dumps(task))
            assert restored.name == task.name
            assert restored.input_parameters_definition_name == task.input_parameters_definition_name
            assert restored.executable == task.executable
            assert restored.output_reader_name == task.output_reader_name
            assert ip.input_parameters_registry.definition_for_task(restored) is definition
            assert ip.input_parameters_registry.create_for_task(restored).task_name == name
            assert not hasattr(task, "_input_parameters_registry")
            if name in {"BSFEK", "BSFKK"}:
                # The complete native mode contract above covers both inputs.
                continue
            # CHIXAS needs external physical arrays; its completed input is
            # covered separately.
            out = ip.to_string(validate=name != "CHIXAS")

            direct_only = {"CHI", "CHILANDAU", "OPTABS", "SIGMA", "ARPES", "AIPES", "BAND", "CLPES", "SPLEED", "SCF"}
            if name in _NATIVE_DEFAULTS and name not in direct_only:
                path = tmp_path / (name.lower() + ".in")
                path.write_text(out)
                ip2 = InputParameters.from_file(path)
                assert ip2.to_string() == out
                assert pickle.loads(pickle.dumps(ip)).to_string() == out
                assert ip.copy(copy_values=True).to_string() == out
                assert ip2.task_name == name
                assert ip2.task_definition is InputParameters.task_registry[name]
            else:
                if name in {"ARPES", "AIPES", "BAND", "SPLEED"}:
                    from io import StringIO
                    ip2 = InputParameters.input_parameters_registry.read_for_task(task, StringIO(out))
                    assert ip2.task_name == name
                else:
                    ip2 = definition.read_from_string(out)
                if name in direct_only:
                    assert ip2.TASK.TASK() == name
                    assert pickle.loads(pickle.dumps(ip2)).to_string() == ip2.to_string()
            if name in {"ARPES", "AIPES", "BAND", "SPLEED"}:
                from io import StringIO
                assert re.search(rf"(?m)^TASK\s+{name}\s*$", out)
                registry = InputParameters.input_parameters_registry
                missing = re.sub(rf"(?m)^(TASK\s+){name}\b", r"\1", out, count=1)
                assert missing != out
                with pytest.raises(pp.ParseBaseException):
                    registry.read_for_task(task, StringIO(missing))
            if name in {"ARPES", "AIPES", "BAND", "SPLEED", "CLPES"}:
                assert ip.TASK.CRYS_VECS() is False
                assert "CRYS_VEC" not in ip.TASK
                assert "CRYS_VECS" not in out
            if name in _NATIVE_DEFAULTS:
                _check_native_defaults(name, ip, out)
            np.testing.assert_equal(ip.to_dict(), ip2.to_dict())
            if name in {"SCF", "DOS"}:
                _check_absolute_energy_precedence(ip, -.2)

            if name in {"ARPES", "AIPES", "BAND", "SPLEED", "CLPES"}:
                from io import StringIO
                ip.TASK.CRYS_VECS = True
                text = ip.to_string(validate=True)
                assert "CRYS_VECS" in text
                assert ip2.TASK.CRYS_VECS() is False
                ip2.read_from_file(StringIO(text))
                assert ip2.TASK.CRYS_VECS() is True
                assert ip2.task_name == name
                if name in {"ARPES", "SPLEED"}:
                    ip.SPEC_EL.THETA = [45., 45.]
                    np.testing.assert_array_equal(ip.copy(copy_values=True).SPEC_EL.THETA(), [45., 45.])
                    ip.SPEC_EL.THETA.clear()

            if name == "ARPES":
                ip.SPEC_EL.K1.set([1., 0.])
                with pytest.raises((DataValidityError, DataValidityErrors), match="requires NK1"):
                    ip.validate("save")
                ip.SPEC_EL.K1.set([0., 0.])
                ip.SPEC_EL.NK1.set(1)
                q = definition.read_from_string(ip.to_string())
                assert q.SPEC_EL.NK1() == 1

            if name == "SCF":
                ip.MODE.MDIR[1] = 1.0, 1.0, 1.0
                ip.MODE.MDIR[4] = 1.0, 1.0, 1.0
                ip2 = definition.read_from_string(ip.to_string())
                np.testing.assert_equal(ip.to_dict(), ip2.to_dict())

            if name in {"SCF", "DOS", "TDOBS", "ARPES"}:
                _check_empty_adsi_roundtrip(ip)

    @pytest.mark.slow
    def test_definitions(self):
        path = os.path.join(os.path.dirname(__file__), "../examples")

        def check(parameters, name):
            assert parameters.name == name
            uname = name.upper()
            assert parameters.__class__ is InputParameters
            assert parameters["CONTROL"]["ADSI"]() == uname
            assert parameters.TASK.TASK() == uname

        for filename_entry in os.listdir(path):
            try:
                if not filename_entry.endswith(".in"):
                    continue
                filename = os.path.join(path, filename_entry)
                assert filename_entry[:-3].upper() in InputParameters.definitions
                definition = InputParameters.definitions[filename_entry[:-3].upper()]
                name = filename_entry[:-3]
                parameters = InputParameters.from_file(filename)
                assert parameters._definition is definition
                check(parameters, name)
                assert parameters.task_definition is not None
                assert (
                    parameters._definition
                    is parameters.input_parameters_registry.definition_for_task(
                        parameters.task_definition
                    )
                )

                if name == "jxc":
                    assert parameters.TASK.DMI()
                if name == "scf":
                    assert "MODE" not in parameters.to_string()

            except Exception as exc:
                raise Exception(
                    f'Parsing of "{filename_entry}" failed with the reason: \n {exc}'
                ).with_traceback(exc.__traceback__)

        definition = InputParameters.definitions["PHAGEN"]
        definition["TASK"]["TASK"].default_value = "scf"
        parameters = definition.read_from_file(os.path.join(path, "phagen.in"))
        assert parameters.TASK.TASK() == "PHAGEN"

        with tempfile.TemporaryFile("w+") as fp:
            parameters.save_to_file(fp)
            fp.seek(0)
            out = fp.read()
            assert "TASKPHAGEN" in re.sub(r"\s", "", out)
        definition["TASK"]["TASK"].default_value = "PHAGEN"
