"""Common native KKRSPEC SPEC_INPUT sections and runtime behavior."""

import numpy as np

from ....common.configuration_definitions import case
from ....common.configuration_expressions import Equal, If, IsSet, Not, Or
from ....common.warnings import DataValidityError, DataValidityWarning, only_complete
from ....common.grammar_types import Integer, Real, SetOf, DefKeyword, Keyword, Range, flag
from ....sprkkr.sprkkr_grammar_types import Site
from ...input_parameters_definitions import (
    InputValueDefinition as V,
    InputSectionDefinition as Section,
)
from ...task_definition import TaskDefinition
from ...task_file import TaskFile
from ...tasks.shared.spec_files import (
    spec_result_files, infer_spec_outputs, annotate_spec_outputs, unused_polarization_file,
)
from ..sections import CONTROL, TAU, ENERGY, SITES


def spec_task_definition(name, *, experimental=True, output_reader="SPEC", extra_output_files=()):
    """Declare one native KKRSPEC task without constructing its IPD."""
    return TaskDefinition(
        name, supports={"3d", "2d"}, experimental=experimental,
        executable="kkrspec", mpi=False, output_reader=output_reader,
        input_files=(TaskFile("input.inp", condition=Equal("TASK.INPVER", 0)),
                     TaskFile("struc.inp", condition=Equal("TASK.STRVER", 0))),
        result_files=(TaskFile(spec_result_files),),
        output_files=("{DATASET_ADSI}_SPEC.out",
                      TaskFile("{DATASET_ADSI}.dos", collect=False,
                               info="Auxiliary DOS header"),
                      TaskFile("{DATASET_ADSI}_data_pol2.spc", collect=False, optional=True,
                               condition=unused_polarization_file,
                               info="Unused second photon polarization header"),
                      *extra_output_files),
        infer_output_files=infer_spec_outputs,
        annotate_result_files=annotate_spec_outputs,
    )


# Old input.inp supplies its own optical potentials and photon energy.
MODERN_INPUT = Equal("TASK.INPVER", 1)


_MOMENTUM_SCAN = IsSet("SPEC_EL.K1", allow_dangerous=True)
_SECOND_MOMENTUM_VECTOR = IsSet("SPEC_EL.K2", allow_dangerous=True)


@only_complete
def _validate_angular_scan(SPEC_EL):
    if not MODERN_INPUT(SPEC_EL) or _MOMENTUM_SCAN(SPEC_EL):
        return

    for angle, count in (("THETA", "NT"), ("PHI", "NP")):
        bounds = SPEC_EL[angle](allow_dangerous=False)
        points = SPEC_EL[count](allow_dangerous=False)
        if bounds is None or points is None:
            continue
        has_range = not np.isscalar(bounds) and abs(bounds[-1] - bounds[0]) > 1e-5
        if has_range and points == 1:
            yield DataValidityError(
                f"A nonzero {angle} range requires {count} >= 2.",
                paths=(f"SPEC_EL.{angle}", f"SPEC_EL.{count}"),
            )
        elif not has_range and points > 1:
            # At fixed PHI, BETA1 is required; BETA2 enables rotation.
            if angle == "PHI" and SPEC_EL.BETA1() is not None:
                if SPEC_EL.BETA2() is None:
                    yield DataValidityWarning("BETA1 alone does not activate the sample tilt; specify BETA2 as well.")
                continue
            alternative = " or a sample-tilt scan (explicit BETA1 and BETA2)" if angle == "PHI" else ""
            yield DataValidityError(
                f"{count} > 1 requires a nonzero {angle} range{alternative}.",
                paths=(f"SPEC_EL.{angle}", f"SPEC_EL.{count}"),
            )


def _tilt_axis_required(option):
    section = option._parent
    if not MODERN_INPUT(section):
        return False  # The number of azimuthal points comes from input.inp.
    if _MOMENTUM_SCAN(section):
        points = section["NK2"](allow_dangerous=False) if _SECOND_MOMENTUM_VECTOR(section) else 1
    else:
        points = section["NP"](allow_dangerous=False)
    # A tilt requires BETA for one point or BETA2 for a scan.
    return points is not None and section["BETA2" if points > 1 else "BETA"](allow_dangerous=False) is not None


def SPEC_ENERGY(*, eminev=-8.0, emaxev=5.0, ne=300,
                imv_ini_ev=0.05, imv_fin_ev=2.0,
                **kwargs):
    """The energy mesh and optical potentials shared by SPEC_INPUT."""
    energy = ENERGY(
        single_contour=True,
        eminev=eminev, emaxev=emaxev, ne=ne,
        add=[
            V("EWORK_EV", Real(min=0), 4.2, condition=MODERN_INPUT, info="Work function in eV."),
            V("IMV_INI_EV", Real(min=0), imv_ini_ev, condition=MODERN_INPUT,
              info="Imaginary part of the potential in eV (initial state)"),
            V("IMV_FIN_EV", Real(min=0), imv_fin_ev, condition=MODERN_INPUT,
              info="Imaginary part of the potential in eV (final state)"),
        ],
        **kwargs,
    )
    energy["GRID"].fixed_value = 1
    return energy


def SPEC_TASK(task):
    return Section(
        "TASK",
        [
            V(
                "TASK",
                DefKeyword(task),
                is_required=True,
                is_optional=False,
                name_in_grammar=False,
                info="Type of the calculation",
            ),
            V("IQ_AT_SURF", Site.I, 1),
            V("MILLER_HKL", SetOf(int, length=3), [0, 0, 1]),
            V("CRYS_VECS", False, info="Use nonprimitive crystal vectors to interpret Miller indices for the 3D surface."),
            V(
                "STRVER",
                Integer(min=0, max=1),
                1,
                is_expert=True,
                is_always_added=True,
                info="Set to 0 to supply the surface structure in struc.inp manually.",
            ),
            V(
                "INPVER",
                Integer(min=0, max=1),
                1,
                is_expert=True,
                is_always_added=True,
                info="Set to 0 to use the legacy rslab input.inp file.",
            ),
        ],
        is_optional=False,
    )


def SPEC_PH(*, ephot=25.0, allow_nonpositive_energy=False):
    return Section(
        "SPEC_PH",
        [
            V("EPHOT", float if allow_nonpositive_energy else Real(gt=0), ephot,
              info="Photon energy in eV"),
            V("THETA", 45.0, info="Direction of the photon (polar angle)"),
            V("PHI", 0.0, info="Direction of the photon (azimuthal angle)"),
            V("POL_P", Keyword("P", "S", "C+", "C-"), is_required=False,
              info="Photon polarization; overrides NPOL, ICIRC and IDREH when specified."),
            V(
                "NPOL",
                Keyword(
                    {
                        1: "p-pol or rcp or elliptical (depends on icirc, etc.)",
                        2: "s-pol or lcp or elliptical (depends on icirc, etc.)",
                    }
                ),
                expert=1,
                info="Single photon polarization; SPR-KKR 9.7 writes only one spectrum.",
            ),
            V(
                "ICIRC",
                Keyword(
                    {
                        0: "elliptically pol. light: alq, delq arbitrary",
                        1: "linear pol. light: alq arbitrary, delq=0",
                        2: "circular pol. light: alq=45, delq = 90",
                    }
                ),
                expert=1,
                info="controls the polarization and dichroism",
            ),
            V(
                "IDREH",
                Keyword(
                    {
                        0: "linearly polarized (equals icirc=1)",
                        1: "right circular polarization",
                        -1: "left circular polarization",
                    }
                ),
                expert=0,
                info="Helicity of the photons",
            ),
            V("ALQ", expert=45.0, info="Orientation of the polarization vector or polarization ellipse."),
            V(
                "DELQ",
                expert=0.0,
                info="Phase shift between polarization components; DELQ=90° for circular polarization.",
            ),
            V(
                "IFSP",
                Keyword({0: "fixed", 1: "variable"}),
                is_expert=True,
                is_required=False,
                info="Photon azimuth angle type",
            ),
            V("THETA_FIX", float, is_expert=True, info="Light and electrons are at fixed polarization angle"),
        ],
        condition=MODERN_INPUT,
        info="",
    )


def _single_angle(value):
    return np.isscalar(value) or bool(value[0] == value[-1]) or "Specify a single electron angle, not a scan."


def SPEC_EL(*, theta=0., phi=0., spol=2, angular_scan=True, momentum=True):
    angle = Range(float, condition=None if angular_scan else _single_angle)
    fixed_count = None if angular_scan else 1
    amplitudes = Or(*(IsSet(f"SPEC_EL.Q{i}", explicit=True) for i in range(1, 5)))
    validators = [_validate_angular_scan] if angular_scan else []
    geometry = []
    cases = {Not(MODERN_INPUT): []}
    if momentum:
        geometry.append(
            V("K1", Range(float), condition=MODERN_INPUT, is_required=False,
              info="First momentum-space scan vector; selects momentum rather than angular coordinates.")
        )
        cases[_MOMENTUM_SCAN] = [
            V("NK1", Integer(min=1), is_required=True,
              info="Number of momentum points along K1."),
            V("KA", Range(float), is_required=False, info="Origin of the momentum-space scan."),
            V("K2", Range(float), is_required=False, info="Second momentum-space scan vector."),
            V("NK2", Integer(min=1), condition=_SECOND_MOMENTUM_VECTOR, is_required=True,
              info="Number of momentum points along K2."),
        ]
    cases[True] = [
        V("THETA", angle, [theta, theta], info="Electron polar-angle range", is_required=False),
        V("NT", Integer(min=1), 1, fixed_value=fixed_count,
          info="Number of polar-angle points.", is_required=False),
        V("PHI", angle, [phi, phi], info="Electron azimuthal-angle range", is_required=False),
        V("NP", Integer(min=1), 1, fixed_value=fixed_count,
          info="Number of azimuthal-angle points.", is_required=False),
    ]
    geometry.extend(case(cases, strict=False))

    return Section(
        "SPEC_EL",
        [
            V(
                "TYP",
                Keyword(
                    {
                        0: "i(e) diagram",
                        1: "rotation diagram -> phi scan",
                        2: "scattering-angle diagram -> theta scan",
                        3: "orthonormal projection",
                        4: "stereographic projection",
                    },
                    description="3,4 only for angular resolved\npe (ups, xps) note: nt=np-> nx,ny",
                ),
                expert=1,
                info="Crystal coordinates in splout, xpsrun, or upsrun",
            ),
            *geometry,
            V("POL_E", Keyword("PZ", "PX", "PY"), If(amplitudes, None, "PZ"),
              condition=MODERN_INPUT, info="Electron spin-polarization axis."),
            V("SPOL", int, spol, is_required=False, info="Spin-polarization mode of the electron calculation."),
            V("PSPIN", SetOf(float, length=3), is_required=False, info="Electron spin-polarization vector."),
            V("BETA", float, is_required=False, info="Fixed sample tilt for one azimuthal point."),
            V("BETA1", float, is_required=False, info="Initial sample tilt for multiple azimuthal points. Native default -30 degrees; required explicitly for an angular scan at fixed PHI."),
            V("BETA2", float, is_required=False, info="Final sample tilt; activates the tilt scan."),
            V("ROTAXIS", SetOf(float, length=3), is_required=_tilt_axis_required, info="Axis of the sample rotation."),
            V("POL_TILT", flag, False, condition=MODERN_INPUT, info="Rotate the electron polarization vector during a sample-tilt scan."),
            V("ISTR", SetOf(int, length=2), expert=[0, 0], info="beam number (h,k)"),
            V(
                "Q1",
                complex,
                expert=1.0 + 0.0j,
                info="Amplitude 1 of the photoelectron used in spin polarized calculations",
            ),
            V(
                "Q2",
                complex,
                expert=0.0 + 0.0j,
                info="Amplitude 2 of the photoelectron used in spin polarized calculations",
            ),
            V(
                "Q3",
                complex,
                expert=0.0 + 0.0j,
                info="Amplitude 3 of the photoelectron used in spin polarized calculations",
            ),
            V(
                "Q4",
                complex,
                expert=1.0 + 0.0j,
                info="Amplitude 4 of the photoelectron used in spin polarized calculations",
            ),
        ],
        validators=validators,
    )


def SPEC_STR(*, n_layer=50, nlat_g_vec=57):
    return Section(
        "SPEC_STR",
        [
            V("N_LAYDBL", SetOf(Integer(min=0), length=2), [10, 10]),
            V("NLAT_G_VEC", Integer(min=1), nlat_g_vec, info="Number of surface reciprocal-lattice vectors."),
            V("N_LAYER", Integer(min=1), n_layer, info="Number of layers."),
            V("SURF_BAR", SetOf(float), [0.25, 0.25]),
            V("TRANSP_BAR", flag, False),
        ],
    )


def spec_sections(task, *, energy=None, photon=None, electron=None, structure=None):
    """Assemble fresh SPEC sections; supply replacements, or omit photon with False."""
    sections = [
        CONTROL(task),
        TAU(),
        SPEC_ENERGY() if energy is None else energy,
        SITES(nl=4),
        SPEC_TASK(task),
    ]
    if photon is not False:
        sections.append(SPEC_PH() if photon is None else photon)
    sections.extend([
        SPEC_EL() if electron is None else electron,
        SPEC_STR() if structure is None else structure,
    ])
    return {section.name: section for section in sections}
