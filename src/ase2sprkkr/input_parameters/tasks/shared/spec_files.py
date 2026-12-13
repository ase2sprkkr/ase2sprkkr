"""Shared declarative native KKRSPEC file specifications.

Filename selection and scientific output metadata are shared by all SPEC tasks.
"""


from pathlib import Path

from ...task_file import TaskFile


_SPECTRUM_SUFFIXES = ("_data.spc", "_data_pol1.spc", "_data_pol2.spc")


def spec_result_files(parameters):
    """Select the native spectrum filenames once for the shared SPEC schema."""
    from ...definitions.shared.filenames import dataset_adsi

    dataset = dataset_adsi(parameters)
    if not dataset:
        raise ValueError("Required SPEC file name has unset DATASET_ADSI")

    if parameters.TASK.INPVER() == 0:
        # Legacy input.inp supplies IBLOCH and NPOL; the Python input
        # parameters cannot predict which native SPC files will be written.
        return tuple(TaskFile(dataset + suffix, optional=True)
                     for suffix in _SPECTRUM_SUFFIXES)

    # BAND/SPLEED do not use photon polarization. For the other tasks NPOL,
    # not POL_P, determines whether one or two spectra are produced.
    single = (parameters.TASK.TASK() in ("BAND", "SPLEED")
              or str(parameters.SPEC_PH.NPOL()) not in ("0", "3"))
    return tuple(dataset + suffix
                 for suffix in (_SPECTRUM_SUFFIXES[:1] if single else _SPECTRUM_SUFFIXES[1:]))


def infer_spec_outputs(result):
    """Infer exact optional native spectrum names when the input is absent."""
    if result.output_file is not None:
        output = Path(result.output_file).name
        if output.endswith("_SPEC.out"):
            dataset = output[:-len("_SPEC.out")]
            return tuple(dataset + suffix for suffix in _SPECTRUM_SUFFIXES)
    return ()


def annotate_spec_outputs(result, paths, declarations):
    """Describe selected spectra, not merely files having an SPC header."""
    spectra = sorted({path for path in paths if path.suffix.lower() == ".spc"})
    file_type = {"band": "band_spc", "spleed": "spleed_spc"}.get(result.task_name, "spc")
    if spectra and result.task_name == "spleed":
        parameters = result.input_parameters
        if ((parameters is not None and str(parameters.SPEC_EL.TYP()) == "0")
                or getattr(result, "spleed_intensity", None) is not None):
            file_type = None
    if file_type is not None:
        for index, path in enumerate(spectra, 1):
            yield path, TaskFile(path, type=file_type, scientific=True,
                                 result_name="SPC" if index == 1 else f"SPC_{index}")
    from ....outputs.file_provenance import match_result_declarations

    yield from match_result_declarations(
        Path(result.directory), declarations, tuple(path for path in paths if path.suffix.lower() != ".spc"),
    )
