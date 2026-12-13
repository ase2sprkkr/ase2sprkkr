"""Helpers for task-specific auxiliary file manifests."""

import os
from functools import partial

from ...task_file import TaskFile
from ....common.configuration_expressions import And, Greater, IsSet, Not, Value
from .filenames import dataset_adsi


def _optional_value(section, name):
    try:
        return section[name]()
    except KeyError:
        return None


def orbital_label(angular_momentum):
    """Return SPR-KKR's one-character FUNTXTL label for orbital angular momentum."""
    angular_momentum = int(angular_momentum)
    if angular_momentum <= 2:
        return "spd"[angular_momentum]
    return chr(ord("f") + angular_momentum - 3)


def tau_filename(parameters):
    """Return the effective native TAU-directory file path."""
    filename = _optional_value(parameters.TAU, "TAUDIR")
    if not filename:
        filename = dataset_adsi(parameters) + ".tau.dir"

    filename = os.fspath(filename)
    if os.path.isabs(filename):
        return filename

    taupath = _optional_value(parameters.TAU, "TAUPATH")
    return os.path.join(taupath, filename) if taupath else filename


TAU_DIR = TaskFile(tau_filename, kind="directory")


TAU_CACHE = TaskFile(tau_filename, kind="directory", condition=Value("CONTROL.RDTAU"))
TAU_OUTPUT = TaskFile(tau_filename, kind="directory", optional=True,
                      condition=And(Value("CONTROL.WRTAU"), Not(Value("CONTROL.RDTAU", default=False))))


XRAY_RATE = TaskFile("{DATASET_ADSI}_*_{TASK.CL:xray_shell}.rat", kind="pattern")


def nr_spectroscopy_files(extension):
    # D/E/W carry L1,L2 and two spin labels; DE carries only L1,L2.
    return (
        TaskFile("{DATASET_ADSI}.*.{TASK.CL:xray_shell}." + extension, kind="pattern"),
        TaskFile("{DATASET_ADSI}.*.{TASK.CL:xray_shell}." + extension + ".??",
                 kind="pattern", condition=Value("TASK.CALCLS")),
        *(TaskFile(pattern, kind="pattern", condition=Value("TASK.OUTGNU"))
          for pattern in ("D??[UD][UD]", "E??[UD][UD]", "W??[UD][UD]", "DE??")),
    )


_MOMENTUM_2D = IsSet("TASK.OUTPUT_MODE")


def momentum_suffix(task, extension, md2d, emd2d=None):
    mode = task.OUTPUT_MODE()
    if mode == "EMD2D":
        return emd2d or md2d
    if mode == "MD2D":
        return md2d
    return "." + extension


def _momentum_spectra(extension, md2d, emd2d, parameters):
    suffix = momentum_suffix(parameters.TASK, extension, md2d, emd2d)
    dataset = dataset_adsi(parameters)
    for part in ("BND", "COR", "TOT"):
        yield f"{dataset}_{part}{suffix}"


def momentum_density_files(extension, *, md2d_suffix, emd2d_suffix=None):
    """BND/COR/TOT spectra and the auxiliary 1D diagnostic dump."""
    return (
        TaskFile(partial(_momentum_spectra, extension, md2d_suffix, emd2d_suffix),
                 scientific=True),
        TaskFile("{DATASET_ADSI}_data." + extension,
                 condition=And(Not(_MOMENTUM_2D), Greater("CONTROL.PRINT", 0))),
    )
