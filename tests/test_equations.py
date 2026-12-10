"""Known aqueous balances, checked with and without Numba compilation."""

import numpy as np
import pytest

from smew._utils import (
    BIOGEOCHEM_REDUCED_SYSTEM,
    BIOGEOCHEM_SYSTEM,
    _solve_system,
    _solver_work_size,
)
from smew.equations import (
    BIOGEOCHEM_N_UNKNOWNS,
    BIOGEOCHEM_REDUCED_N_UNKNOWNS,
    biogeochem_equations,
    biogeochem_reduced_equations,
    biogeochem_reduced_to_full,
    water_alk_equations,
    water_alk_residual,
)


def _exact_biogeochem_case(*, with_al=True):
    """Build a physically consistent state and parameter tuple for 16D vs 2D tests."""
    n, Zr, s = 0.45, 0.25, 0.5
    nZr1000 = n * Zr * 1000.0
    nZrs1000 = nZr1000 * s
    k1, k2, k_H, k_w = 4.45e-7, 4.69e-11, 0.83, 1.0e-14
    CEC_tot, conv_Al = 10.0, 1.0
    K1, K2, K3, K4 = 1.0e-5, 1.0e-5, 1.0e-5, 1.0e-7
    K_Ca_Al, K_Ca_Mg, K_Ca_Na, K_Ca_K, K_Ca_H = 1.0, 0.6, 0.2, 0.05, 1.0e-4

    H = 1.0e-6
    CO2_w = 1.0e-4
    r = 20.0
    r2 = r * r

    f_Mg, f_Na, f_K = 0.20, 0.10, 0.05
    f_H = H * r / (K_Ca_H ** 0.5)
    if with_al:
        f_Ca = 0.50
        f_Al = 1.0 - (f_Ca + f_Mg + f_Na + f_K + f_H)
    else:
        f_Al = 0.0
        f_Ca = 1.0 - (f_Mg + f_Na + f_K + f_H)

    Ca = f_Ca / r2
    Mg = f_Mg * K_Ca_Mg / r2
    Na = f_Na * (K_Ca_Na ** 0.5) / r
    K = f_K * (K_Ca_K ** 0.5) / r

    alpha_Al = H**4 / (H**4 + H**3 * K1 + H**2 * K1 * K2 + H * K1 * K2 * K3 + K1 * K2 * K3 * K4)
    Al = f_Al * conv_Al * (K_Ca_Al ** 0.5) / (r**3)
    Al_w = Al / alpha_Al

    Alk = k1 * CO2_w / H + 2.0 * k1 * k2 * CO2_w / (H**2) - H + k_w / H
    R_alk = (f_Mg + f_Ca + f_Na + f_K) * CEC_tot

    Alk_tot = R_alk + Alk * nZrs1000
    IC_tot = (CO2_w * (1.0 + k1 / H + k2 * k1 / (H**2)) * s + (CO2_w / k_H) * (1.0 - s)) * nZr1000
    Al_tot = Al_w * nZrs1000 + (f_Al / 3.0) * CEC_tot * conv_Al
    Mg_tot = Mg * nZrs1000 + 0.5 * f_Mg * CEC_tot
    Ca_tot = Ca * nZrs1000 + 0.5 * f_Ca * CEC_tot
    Na_tot = Na * nZrs1000 + f_Na * CEC_tot
    K_tot = K * nZrs1000 + f_K * CEC_tot

    parameters = np.array((
        Alk_tot, n, Zr, s, IC_tot, k1, k2, k_H, k_w,
        CEC_tot, conv_Al, Al_tot, K1, K2, K3, K4,
        Mg_tot, Ca_tot, Na_tot, K_tot,
        K_Ca_Al, K_Ca_Mg, K_Ca_Na, K_Ca_K, K_Ca_H,
    ), dtype=np.float64)
    full_state = np.array((
        Alk, CO2_w, H, R_alk, Al_w, Al, Mg, Ca, Na, K,
        f_Al, f_Mg, f_Na, f_K, f_H, f_Ca,
    ), dtype=np.float64)
    reduced_state = np.array((np.log(H), np.log(r)), dtype=np.float64)
    return parameters, full_state, reduced_state


@pytest.mark.parametrize("alkalinity,expected", (
    (0., -0.00101901),
    (0.002, 0.00098099),
    (-0.001, -0.00201901),
    (0.00101901, 0.),
))
def test_water_alk_residual_sign_and_parameter_order(alkalinity, expected):
    # At H=1e-6: HCO3=1e-3, CO3=1e-5, OH=1e-8, hence Alk=0.00101901.
    parameters = (alkalinity, 1e-6, 1e-8, 1e-3, 1e-14)
    assert water_alk_residual(1e-6, *parameters) == pytest.approx(
        expected, rel=1e-13, abs=1e-18,
    )
    assert water_alk_equations(np.array([1e-6]), *parameters) == pytest.approx(
        expected, rel=1e-13, abs=1e-18,
    )


@pytest.mark.parametrize("with_al", (True, False))
def test_biogeochem_reduced_matches_full_system(with_al):
    parameters, exact_full, exact_reduced = _exact_biogeochem_case(with_al=with_al)

    np.testing.assert_allclose(
        biogeochem_equations(exact_full, *parameters), 0.0, atol=1e-14,
    )
    np.testing.assert_allclose(
        biogeochem_reduced_equations(exact_reduced, *parameters), 0.0, atol=1e-14,
    )
    np.testing.assert_allclose(
        biogeochem_reduced_to_full(exact_reduced, *parameters),
        exact_full,
        rtol=1e-13,
        atol=1e-16,
    )

    reduced_guess = exact_reduced + np.array([0.5, -0.4])
    reduced_residual = np.empty(BIOGEOCHEM_REDUCED_N_UNKNOWNS)
    reduced_work = np.empty(_solver_work_size(BIOGEOCHEM_REDUCED_N_UNKNOWNS))
    status = _solve_system(
        BIOGEOCHEM_REDUCED_SYSTEM,
        reduced_guess,
        parameters,
        reduced_residual,
        reduced_work,
        1e-12,
    )
    assert status == 1
    np.testing.assert_allclose(reduced_residual, 0.0, atol=1e-12)

    expanded = np.array(biogeochem_reduced_to_full(reduced_guess, *parameters))
    np.testing.assert_allclose(expanded, exact_full, rtol=1e-10, atol=1e-15)
    np.testing.assert_allclose(
        biogeochem_equations(expanded, *parameters), 0.0, atol=1e-11,
    )

    full_state = exact_full * 1.05
    full_residual = np.empty(BIOGEOCHEM_N_UNKNOWNS)
    full_work = np.empty(_solver_work_size(BIOGEOCHEM_N_UNKNOWNS))
    full_status = _solve_system(
        BIOGEOCHEM_SYSTEM,
        full_state,
        parameters,
        full_residual,
        full_work,
        1e-12,
    )
    assert full_status == 1
    np.testing.assert_allclose(expanded, full_state, rtol=1e-9, atol=1e-14)

    from smew.biogeochem import _solve_biogeochem
    adapted_state = exact_full * 1.05
    adapted_residual = np.empty(BIOGEOCHEM_N_UNKNOWNS)
    adapted_status = _solve_biogeochem(
        True, adapted_state, parameters, adapted_residual,
        np.empty(BIOGEOCHEM_REDUCED_N_UNKNOWNS), np.empty(BIOGEOCHEM_REDUCED_N_UNKNOWNS),
        full_work, 1e-12,
    )
    assert adapted_status == 1
    np.testing.assert_allclose(adapted_state, full_state, rtol=1e-9, atol=1e-14)
    np.testing.assert_allclose(adapted_residual, 0.0, atol=1e-11)


def test_reduced_solve_rejects_invalid_hydrogen_guess_cleanly():
    """A non-positive H guess fails before solving without stale diagnostics."""
    from smew.biogeochem import _solve_biogeochem

    parameters, exact_full, _ = _exact_biogeochem_case()
    state = exact_full.copy()
    state[2] = -1.0e-6
    residual = np.zeros(BIOGEOCHEM_N_UNKNOWNS)
    status = _solve_biogeochem(
        True, state, parameters, residual,
        np.empty(BIOGEOCHEM_REDUCED_N_UNKNOWNS), np.empty(BIOGEOCHEM_REDUCED_N_UNKNOWNS),
        np.empty(_solver_work_size(BIOGEOCHEM_N_UNKNOWNS)), 1e-12,
    )
    assert status == -1
    assert state[2] == -1.0e-6  # offending H is kept for the error message
    np.testing.assert_array_equal(state[[0, 1]], exact_full[[0, 1]])
    assert np.isnan(residual).all()


@pytest.mark.parametrize("compiled", (True, False))
@pytest.mark.parametrize("log_h", (800.0, -800.0))
def test_reduced_expansion_is_finite_safe_at_extreme_hydrogen(compiled, log_h):
    """Extreme trial ln(H) must not raise, and the Al speciation must stay in [0, 1]."""
    parameters, _, _ = _exact_biogeochem_case()
    # py_func is the uncompiled source (absent when Numba JIT is disabled).
    expand = (biogeochem_reduced_to_full if compiled
              else getattr(biogeochem_reduced_to_full, "py_func", biogeochem_reduced_to_full))
    with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
        state = expand(np.array([log_h, 0.0]), *parameters)
    Al_w, Al = state[4], state[5]
    assert np.isfinite(Al_w) and np.isfinite(Al)
    # Free Al3+ fraction -> 1 for very acidic, -> 0 for very alkaline trial H.
    assert Al == (Al_w if log_h > 0 else 0.0)
