"""Native JXC/DMI output filenames shared by task declarations and readers."""

from ..input_parameters.task_file import TaskFile
from ..input_parameters.definitions.shared.filenames import dataset_adsi


_COUPLING_FILES = {
    "_J_ij.dat": "jxc", "_JJij.dat": "jxc", "_XCPLTEN_Jij.dat": "jxc",
    "_XCPLTEN_Dij.dat": "dij", "_DMIVEC_Dij.dat": "dmi",
    "_Dij_x.dat": "dmi_x", "_Dij_y.dat": "dmi_y", "_Dij_z.dat": "dmi_z",
}


def coupling_result_name(filename):
    """Return the scientific result name for a native coupling file."""
    name = filename.lower()
    return next((key for suffix, key in _COUPLING_FILES.items()
                 if name.endswith(suffix.lower())), None)


def _coupling_file(dataset, suffix):
    return TaskFile(dataset + suffix, type="jxc",
                    result_name=_COUPLING_FILES[suffix])


def coupling_files(parameters):
    dataset = dataset_adsi(parameters)
    if parameters.CONTROL.CLUTYPE() == "embedded":
        # CLUXCPLTENSOR writes both exchange and DM-vector outputs even
        # when only DMI is requested; the names differ from periodic KKRGEN.
        yield _coupling_file(dataset, "_JJij.dat")
        yield TaskFile(f"{dataset}_Jij_*.agr", kind="pattern")
        for axis in "xyz":
            yield _coupling_file(dataset, f"_Dij_{axis}.dat")
        yield TaskFile(f"{dataset}_Dij_[xyz]_*.agr", kind="pattern")
        return

    if parameters.TASK.JXC():
        if parameters.MODE.MODE() == "SP-SREL":
            yield _coupling_file(dataset, "_J_ij.dat")
            yield TaskFile(f"{dataset}_Jij_*.agr", kind="pattern")
        else:
            yield _coupling_file(dataset, "_XCPLTEN_Jij.dat")
            yield TaskFile(f"{dataset}_XCPLTEN_Jij_*.agr", kind="pattern")
            yield _coupling_file(dataset, "_XCPLTEN_Dij.dat")
            yield TaskFile(f"{dataset}_XCPLTEN_Dij_[xyz]_*.agr", kind="pattern")
    if parameters.TASK.DMI():
        yield _coupling_file(dataset, "_DMIVEC_Dij.dat")
        yield TaskFile(f"{dataset}_DMIVEC_Dij_[xyz]_*.agr", kind="pattern")
