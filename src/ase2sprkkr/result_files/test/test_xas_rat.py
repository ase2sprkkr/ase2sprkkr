"""Test that RATResultFile.generate_data() reproduces the reference Fortran
XAS output for the Cu L2,3 example.
"""

import os

import numpy as np
import pytest

from ..grace import read_agr
from scipy.interpolate import interp1d

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------

DIRNAME = os.path.dirname(__file__)
RAT_FILE = os.path.join(DIRNAME, "..", "examples", "Cu_XAS_Cu_L23.rat")
REF_XAS_AGR = os.path.join(DIRNAME, "xas_Cu_L23_x.agr")
REF_SUMR_AGR = os.path.join(DIRNAME, "xas_Cu_L23_sumrule.agr")


def test_generated_cache_tracks_fermi_and_can_be_cleared_explicitly(monkeypatch):
    from ase2sprkkr.result_files.definition_registry import result_file_definition_registry

    result = result_file_definition_registry["RAT"].create_object()
    calls = []

    def compute(self, **kwargs):
        calls.append(self.EFERMI())
        return {"fermi": self.EFERMI()}

    monkeypatch.setattr(type(result), "compute_data", compute)
    result.EFERMI = 0.1
    first = result.generate_data()
    assert result.generate_data() is first
    result.EFERMI = 0.2
    assert result.generate_data() == {"fermi": 0.2}
    result.clear_cached_data()
    assert result.generate_data() == {"fermi": 0.2}
    assert calls == [0.1, 0.2, 0.2]


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


@pytest.fixture(scope="module")
def rat_result():
    from ase2sprkkr.result_files.definitions.rat import RATResultFile

    # Do not hide a broken RAT parser behind the unknown-format fallback.
    result = RATResultFile.from_file(RAT_FILE, try_only="RAT", unknown=False)
    assert result.GROUPS[0].DATA[0].DATA().shape == (6, 3)
    assert result.GROUPS[0].DATA[0].DATA()["ADD"][0].tolist() == ["(+)", "(-)", "(z)"]
    return result


@pytest.fixture(scope="module")
def generated_data(rat_result):
    # Fortran default: WGAUSS = 0.0 (no Gaussian broadening)
    # Fortran uses Fuggle-Inglesfield core-hole widths — request by name
    return rat_result.generate_data(
        gauss_width=0.0, core_hole_width="fuggle-inglesfield",
    )


@pytest.fixture(scope="module")
def ref_xas():
    d = read_agr(REF_XAS_AGR).data
    pol = d.get("G1.S0")
    diff = d.get("G0.S0")
    if pol is None:
        raise RuntimeError(f"Reference XAS file {REF_XAS_AGR} missing G1.S0 block")
    if diff is None:
        diff = np.zeros_like(pol)
    return pol, diff  # (polarization_avg, difference)


@pytest.fixture(scope="module")
def ref_sumrule():
    d = read_agr(REF_SUMR_AGR).data
    spin = d.get("G1.S0")
    orb = d.get("G0.S0")
    if spin is None or orb is None:
        raise RuntimeError(f"Reference sumrule file {REF_SUMR_AGR} missing expected blocks")
    return spin, orb  # (spin SSR, orbital OSR) – normalised to max=100


class TestPlotCaptions:
    def test_subject_is_derived_from_header_tables(self, rat_result):
        assert rat_result.absorbing_element == "Cu"
        assert rat_result.system_formula == "Cu"
        assert rat_result.spectrum_subject == "of Cu in Cu"
        assert rat_result.xray_edge == r"L_{2,3}"


# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------


def test_polarization_spectrum_matches_fortran(generated_data, ref_xas):
    ref_pol, _ = ref_xas
    energy, spectrum = generated_data["ENERGY"], generated_data["XAS"][0]
    ref_energy, reference = ref_pol.T
    assert len(energy) == len(reference)
    assert np.max(np.abs(energy - ref_energy)) < 0.01
    assert abs(energy[np.argmax(spectrum)] - ref_energy[np.argmax(reference)]) < 0.5
    assert 0.80 < spectrum.max() / reference.max() < 1.20

    aligned = interp1d(energy, spectrum, bounds_error=False, fill_value=0)(ref_energy)
    significant = reference > 0.05
    ratios = aligned[significant] / reference[significant]
    assert 0.90 < np.median(ratios) < 1.10
    assert np.sqrt(np.mean((ratios - 1) ** 2)) < 0.15

    assert spectrum.max() > 1.0
    trough = spectrum[(energy > 13) & (energy < 17)].min()
    assert trough < 0.75
    assert spectrum[(energy > 19) & (energy < 26)].max() > trough


class TestDifferenceSpectrum:
    """For a non-magnetic Cu calculation the difference spectrum must be
    effectively zero (floating-point noise level)."""

    def test_three_input_polarizations_default_to_mcd(self, rat_result, generated_data, ref_xas):
        """Like XBand, RXAS must use + and - unless MLD is requested."""
        assert np.max(np.abs(ref_xas[1][:, 1])) < 1e-6
        mcd = generated_data
        mld = rat_result.compute_data(
            gauss_width=0.0, core_hole_width="fuggle-inglesfield", mld=True,
        )

        # Cu's + and - spectra are identical to floating-point precision.  Its
        # z spectrum differs slightly, making this sensitive to selecting the
        # wrong pair of the three input polarizations.
        assert np.max(np.abs(mcd["XMCD"])) < 1e-14
        assert np.max(np.abs(mld["XMCD"])) > 1e-10
        assert mcd["DICHROISM"] == "XMCD"
        assert mld["DICHROISM"] == "MLD"


class TestSumRuleSpectra:
    """SPIN and ORBIT spectra (sum rules).

    For a non-magnetic Cu calculation the XMCD is zero, so SPIN and ORBIT
    must also be effectively zero (both in Python and in the reference).
    The reference sumrule.agr values are just floating-point noise at
    the ~1e-7 Mb level.
    """

    def test_spin_and_orbit_near_zero(self, generated_data, ref_sumrule):
        ref_spin_arr, ref_orb_arr = ref_sumrule
        if "SPIN" not in generated_data:
            pytest.skip("No SPIN data (n_ktypes <= 1)")

        py_spin = generated_data["SPIN"]
        py_orb = generated_data["ORBIT"]

        # Reference normalised to max=100; check that 100 corresponds to a physically negligible value
        ref_spin = ref_spin_arr[:, 1]
        ref_orb = ref_orb_arr[:, 1]
        py_scale = max(np.max(np.abs(py_spin)), np.max(np.abs(py_orb)))
        ref_scale = max(np.max(np.abs(ref_spin)), np.max(np.abs(ref_orb)))

        # Both should be negligible compared to the polarization-averaged XAS peak
        xas_peak = generated_data["XAS"][0].max()
        assert py_scale / xas_peak < 1e-5, f"Python SPIN/ORBIT not near zero: {py_scale:.2e} vs XAS peak {xas_peak:.3f}"
        assert ref_scale <= 100.1, f"Reference sumrule unexpectedly large: {ref_scale:.1f}"
