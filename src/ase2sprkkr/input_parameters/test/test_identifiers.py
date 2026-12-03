"""Native filename identifiers must be safe in SPR-KKR shell commands."""

import pytest
import pyparsing as pp

from ..input_parameters import InputParameters
from ...common.warnings import DataValidityError


# Both native filename fields share the shell-character restrictions.
@pytest.mark.parametrize("value", [
    "Fe$(id)", "Fe`id`", "Fe|id", "Fe&id", "Fe>out", "Fe<in", "Fe;id",
    "Fe*", "Fe?", "Fe\\name", "Fe name", "Fe\nname",
    "'Fe'", '"Fe"', "Fe#comment", "Fe=value", "Fe[1]", "Fe(1)", "Fe{1}",
])
def test_reject_unsafe_identifiers(value):
    parameters = InputParameters.create("SCF")
    parameters.CONTROL.DATASET = "Fe"
    for name, previous in (("DATASET", "Fe"), ("ADSI", "SCF")):
        with pytest.raises(DataValidityError):
            parameters.CONTROL[name].set(value)
        assert parameters.CONTROL[name]() == previous
        if (name, value) in (("DATASET", "Fe$(id)"), ("ADSI", "Fe*")):
            text = "CONTROL DATASET=Fe POTFIL=Fe.pot\nTASK SCF\n"
            text = (text.replace("DATASET=Fe", "DATASET=Fe$(id)") if name == "DATASET"
                    else text.replace("POTFIL=Fe.pot", "POTFIL=Fe.pot ADSI=bad*name"))
            with pytest.raises((DataValidityError, ValueError, pp.ParseBaseException)):
                parameters._definition.read_from_string(text)


@pytest.mark.parametrize("value", ["-3", "~Fe", ""])
def test_dataset_specific_restrictions(value):
    parameters = InputParameters.create("SCF")
    parameters.CONTROL.DATASET = "Fe"
    with pytest.raises(DataValidityError):
        parameters.CONTROL.DATASET = value
    assert parameters.CONTROL.DATASET() == "Fe"
    if value == "-3":
        with pytest.raises((DataValidityError, ValueError, pp.ParseBaseException)):
            parameters._definition.read_from_string("CONTROL DATASET=-3 POTFIL=Fe.pot\nTASK SCF\n")
    parameters.CONTROL.ADSI = value
    assert parameters.CONTROL.ADSI() == value


@pytest.mark.parametrize("dataset,adsi", [
    ("Fe-3", "SCF"), ("_Fe", "relaxed_2"), (".Fe", "v1.2"),
    ("dir/Fe-3", "~run"), ("../Fe", "běh"),
    ("/tmp/Fe", "~run"), ("dir/-3", ""), ("./-3", "-3"),
    ("Fe+Co@50%!:^~", ""), ("Železo", "běh"), (".", ""), ("..", ""), ("dir/", ""),
    ("sub/-Fe+@%!:^~", "SCF"), ("Fe", "labels/-run+@%!:^~"),
])
def test_safe_native_identifiers(dataset, adsi, tmp_path):
    parameters = InputParameters.create("SCF")
    parameters.CONTROL.DATASET = dataset
    parameters.CONTROL.ADSI = adsi
    assert parameters.CONTROL.DATASET() == dataset
    assert parameters.CONTROL.ADSI() == adsi
    if dataset in ("sub/-Fe+@%!:^~", "Fe", "Železo"):
        parameters.CONTROL.POTFIL = "Fe.pot"
        path = tmp_path / "run.inp"
        parameters.save_to_file(path)
        loaded = InputParameters.from_file(path)
        assert loaded.CONTROL.DATASET() == dataset
        assert loaded.CONTROL.ADSI() == adsi


def test_dataset_validation_checks_the_serialized_relative_path(tmp_path):
    parameters = InputParameters.create("SCF")
    parameters.CONTROL.DATASET = str(tmp_path / "-3")
    parameters.directory = str(tmp_path)
    with pytest.raises(DataValidityError, match="hyphen"):
        parameters.CONTROL.DATASET.validate()


@pytest.mark.parametrize("task", ["TDOBS", "COMPTON", "POSANI"])
def test_absolute_utf8_dataset_keeps_implicit_tau_directory_valid(task, tmp_path):
    parameters = InputParameters.create(task)
    parameters.directory = str(tmp_path)
    parameters.CONTROL.DATASET = str(tmp_path / "Železo/Fe")
    assert parameters.TAU.TAUDIR().endswith(f"Železo/Fe_{task}.tau.dir")
    parameters.TAU.TAUDIR.validate()
