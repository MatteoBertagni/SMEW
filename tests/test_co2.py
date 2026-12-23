"""Native-resolution CO2 accounting and mass-conservation tests."""

from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
import pytest
from numba import config, njit

import smew
from smew.co2 import MM_CO2
from tests.numba_probe import check_released


def _run_pair(
    *,
    duration_days=10,
    dt=1.0 / 24.0,
    conv_mol=1e6,
    pH_in=5.5,
    M_rock_in=2000.0,
    minerals=("forsterite",),
    rock_f_in=(1.0,),
    d_in=(20e-6, 50e-6, 100e-6),
    f_CEC_in=(0.35, 0.25, 0.10, 0.05, 0.0, 0.25),
    co2_multiple=10.0,
    temp_mean=15.0,
    freeze_slice=None,
    v_init=3000.0,
    k_v=3000.0,
    rain_daily=0.01,
    ET0_daily=0.004,
    keyword_wb=1,
    t_app=0.0,
    Si_in=0.0,
    keyword_ssa="linear",
    pore_d_in=None,
    pore_pdf_in=None,
    tau_OC=None,
):
    """Run treated and untreated SMEW simulations under identical hydrology."""
    n_t = int(round(duration_days / dt))
    soil = "loam"
    Zr = 0.3
    rho_soil = 1.2e6
    s_in = 0.55
    _, _, _, _, _, _, n = smew.soil_const(soil)

    rain = np.zeros(n_t, dtype=np.float64)
    rain[:: int(round(2.0 / dt))] = rain_daily * 2.0 / dt
    ET0 = np.full(n_t, ET0_daily, dtype=np.float64)
    temp_soil = np.full(n_t, temp_mean, dtype=np.float64)
    if freeze_slice is not None:
        temp_soil[freeze_slice] = -3.0

    v = smew.veg(v_init, 10.0, k_v, 0.0, temp_soil, dt)

    s, _, _, I, L, T, _, _, _, _ = smew.moisture_balance(
        rain,
        Zr,
        soil,
        ET0,
        v,
        k_v,
        keyword_wb,
        s_in,
        duration_days,
        dt,
        temp_soil=temp_soil if freeze_slice is not None else None,
    )

    CO2_air_in = None if tau_OC is not None else co2_multiple * smew.CO2_atm(conv_mol)
    SOC_in = 0.02 * rho_soil
    _, r_het, r_aut, D = smew.respiration(
        1.0, SOC_in, CO2_air_in, 1.0, soil, s, v, k_v, Zr, temp_soil, dt, conv_mol, tau_OC=tau_OC
    )

    f_CEC_arr = np.asarray(f_CEC_in, dtype=np.float64)
    conc_in, K_CEC = smew.f_CEC_to_conc(f_CEC_arr, pH_in, soil, conv_mol, 1.0)
    CEC_tot = 10.0 * 1e-5 * rho_soil * Zr * conv_mol

    common = dict(
        n=n,
        s=s,
        L=L,
        T=T,
        I=I,
        v=v,
        k_v=k_v,
        RAI=10.0,
        root_d=0.4e-3,
        Zr=Zr,
        r_het=r_het,
        r_aut=r_aut,
        D=D,
        temp_soil=temp_soil,
        pH_in=pH_in,
        conc_in=conc_in,
        f_CEC_in=f_CEC_arr,
        K_CEC=K_CEC,
        CEC_tot=CEC_tot,
        Si_in=Si_in,
        CaCO3_in=0.0,
        MgCO3_in=0.0,
        t_app=t_app,
        mineral=list(minerals),
        rock_f_in=list(rock_f_in),
        d_in=list(d_in),
        psd_perc_in=[0.5, 0.3, 0.2],
        SSA_in=0.0,
        diss_f=1.0,
        dt=dt,
        conv_Al=1.0,
        conv_mol=conv_mol,
        keyword_add=1,
        keyword_ssa=keyword_ssa,
        pore_d_in=pore_d_in,
        pore_pdf_in=pore_pdf_in,
    )

    tr_bg = smew.biogeochem_balance(M_rock_in=M_rock_in, **common)
    untr_bg = smew.biogeochem_balance(M_rock_in=0.0, **common)
    return tr_bg, untr_bg, s, L, T, n, Zr, dt, conv_mol


def _expected_net_atm_drawdown(tr_bg, untr_bg, L, dt, conv_mol):
    """Exact discrete net atmospheric CO2 drawdown in [g CO2 m-2].

    Accounts for soil-to-atmosphere diffusion (Fs), moisture-driven gas advection (ADV),
    and downstream degassing of leached aqueous CO2_w.
    """
    factor = MM_CO2 / conv_mol
    d_fs = tr_bg["Fs"] - untr_bg["Fs"]
    d_adv = tr_bg["ADV"] - untr_bg["ADV"]
    d_co2_w = tr_bg["CO2_w"] - untr_bg["CO2_w"]
    drawdown = np.zeros_like(d_fs)
    drawdown[1:] = np.cumsum(-d_fs[:-1] * dt - d_adv[1:] - L[:-1] * 1000.0 * d_co2_w[:-1] * dt)
    return factor * drawdown


def _cum_alk_leach_diff(tr_bg, untr_bg, L, dt, conv_mol):
    """Exact discrete cumulative alkalinity leaching difference in [g CO2 m-2]."""
    factor = MM_CO2 / conv_mol
    d_alk = tr_bg["Alk"] - untr_bg["Alk"]
    cum = np.zeros_like(d_alk)
    cum[1:] = np.cumsum(L[:-1] * 1000.0 * d_alk[:-1] * dt)
    return factor * cum


@pytest.mark.parametrize(
    "freeze_slice,keyword_wb",
    [
        (None, 1),
        (slice(80, 140), 0),
        (slice(80, 140), 1),
    ],
    ids=["unfrozen", "freeze_thaw_const_s", "freeze_thaw_dynamic_s"],
)
def test_exact_carbon_and_alkalinity_conservation(freeze_slice, keyword_wb):
    tr_bg, untr_bg, s, L, T, n, Zr, dt, conv_mol = _run_pair(
        duration_days=10,
        dt=1.0 / 24.0,
        pH_in=5.5,
        M_rock_in=2000.0,
        minerals=("forsterite",),
        rock_f_in=(1.0,),
        freeze_slice=freeze_slice,
        v_init=1000.0,
        k_v=3000.0,
        keyword_wb=keyword_wb,
    )
    tr = smew.co2_accounting_from_biogeochem(tr_bg, s, L, T, n, Zr, dt, conv_mol)
    untr = smew.co2_accounting_from_biogeochem(untr_bg, s, L, T, n, Zr, dt, conv_mol)
    seq = smew.co2_sequestration(tr, untr)

    # 1. Exact discrete carbon mass conservation:
    # IC_acc + cum_CO2_eff_L == exact net atmospheric CO2 drawdown (including downstream CO2_w degassing).
    expected_drawdown = _expected_net_atm_drawdown(tr_bg, untr_bg, L, dt, conv_mol)
    assert seq["cum_CO2_eff"][-1] > 0.0
    np.testing.assert_allclose(seq["cum_CO2_eff"], expected_drawdown, rtol=1e-10, atol=1e-12)

    # 2. Exact closed CO2 budget:
    # cum_CO2_pot == cum_CO2_eff + uptake + precip + CEC + speciation + soil_CO2.
    budget_total = (
        seq["cum_CO2_eff"]
        + seq["cum_CO2_loss_uptake"]
        + seq["cum_CO2_loss_precip"]
        + seq["cum_CO2_loss_CEC"]
        + seq["cum_CO2_loss_speciation"]
        + seq["cum_CO2_loss_soil_CO2"]
    )
    assert seq["cum_CO2_pot"][-1] > 0.0
    np.testing.assert_allclose(seq["cum_CO2_pot"], budget_total, rtol=1e-8, atol=1e-10)

    # 3. Exact discrete alkalinity mass conservation and direct speciation identity (CO3 - H + OH):
    factor = MM_CO2 / conv_mol
    v_w = n * Zr * s * 1000.0
    d_alk_tot = factor * (tr_bg["Alk_tot"] - untr_bg["Alk_tot"])
    d_alk_aq = factor * (tr_bg["Alk"] - untr_bg["Alk"]) * v_w
    np.testing.assert_allclose(d_alk_tot, seq["cum_CO2_loss_CEC"] + d_alk_aq, rtol=1e-10, atol=1e-12)
    assert seq["cum_CO2_loss_CEC"][-1] > 0.0
    d_alk_leach = _cum_alk_leach_diff(tr_bg, untr_bg, L, dt, conv_mol)
    alk_sinks = (
        seq["cum_CO2_loss_CEC"]
        + d_alk_aq
        + 2.0 * seq["cum_CO2_loss_precip"]
        + seq["cum_CO2_loss_uptake"]
        + d_alk_leach
    )
    np.testing.assert_allclose(seq["cum_CO2_pot"], alk_sinks, rtol=1e-8, atol=1e-10)

    # Verify cum_CO2eq_speciation matches explicit (CO3 - H + OH) formula directly.
    # On frozen intervals (frozen[i - 1]), biogeochem_balance carries forward the frozen
    # equilibrium state rather than re-solving at temp_soil[i], so OH in Alk[i] uses the
    # carried-forward k_w from the last solved step.
    k_w_eff = tr_bg["k_w"].copy()
    frozen_mask = tr_bg["frozen"]
    for idx in range(1, len(k_w_eff)):
        if frozen_mask[idx - 1]:
            k_w_eff[idx] = k_w_eff[idx - 1]
    oh_tr = k_w_eff / tr_bg["H"]
    spec_tr_explicit = tr_bg["CO3"] - tr_bg["H"] + oh_tr
    spec_st_tr = factor * spec_tr_explicit * v_w
    spec_l_tr = np.zeros_like(L)
    spec_l_tr[1:] = np.cumsum(factor * L[:-1] * 1000.0 * spec_tr_explicit[:-1] * dt)
    np.testing.assert_allclose(
        tr["cum_CO2eq_speciation"], (spec_st_tr - spec_st_tr[0]) + spec_l_tr, rtol=1e-10, atol=1e-12
    )

    # Verify cum_CO2_soil_CO2 matches explicit (CO2_w*V_w + CO2_air*V_a) stock change directly.
    v_a = n * Zr * (1.0 - s) * 1000.0
    soil_co2_st_tr = factor * (tr_bg["CO2_w"] * v_w + tr_bg["CO2_air"] * v_a)
    np.testing.assert_allclose(
        tr["cum_CO2_soil_CO2"], soil_co2_st_tr - soil_co2_st_tr[0], rtol=1e-10, atol=1e-12
    )

    # Consistent units: d(cum) == rate * dt unconditionally on every step, and
    # all reaction/water rates are zero while frozen.
    frozen = tr_bg["frozen"]
    for rate_key, cum_key in (
        ("CO2_pot", "cum_CO2_pot"),
        ("CO2_leach", "cum_CO2_leach"),
        ("CO2_uptake", "cum_CO2_uptake"),
    ):
        np.testing.assert_allclose(np.diff(tr[cum_key]), tr[rate_key][:-1] * dt, rtol=1e-12, atol=1e-12)
        if np.any(frozen):
            np.testing.assert_array_equal(tr[rate_key][frozen], 0.0)

    # Additive consistency of cation potentials and uptake splits.
    np.testing.assert_array_equal(
        tr["cum_CO2_pot"],
        tr["cum_CO2_pot_Ca"] + tr["cum_CO2_pot_Mg"] + tr["cum_CO2_pot_K"] + tr["cum_CO2_pot_Na"],
    )
    np.testing.assert_array_equal(
        tr["cum_CO2_uptake"],
        tr["cum_CO2_uptake_active"] + tr["cum_CO2_uptake_passive"],
    )
    np.testing.assert_allclose(
        seq["cum_CO2_loss_uptake"],
        seq["cum_CO2_loss_uptake_active"] + seq["cum_CO2_loss_uptake_passive"],
        rtol=1e-14,
        atol=1e-15,
    )


def test_rock_application_during_freeze():
    # Rock applied mid-freeze must stay intact while frozen and begin weathering at thaw.
    tr_bg, untr_bg, s, L, T, n, Zr, dt, conv_mol = _run_pair(
        duration_days=10,
        dt=1.0 / 24.0,
        M_rock_in=2000.0,
        freeze_slice=slice(48, 120),
        t_app=3.0,  # tt_app = 72, inside freeze_slice
        keyword_wb=1,
    )
    tt_app = 72
    assert np.all(tr_bg["M_rock"][:tt_app] == 0.0)
    np.testing.assert_allclose(tr_bg["M_rock"][tt_app:121], 2000.0, rtol=1e-14)
    np.testing.assert_array_equal(tr_bg["EW"][:, :120], 0.0)
    assert tr_bg["EW"][0, 120] > 0.0
    assert tr_bg["M_rock"][-1] < 2000.0

    tr = smew.co2_accounting_from_biogeochem(tr_bg, s, L, T, n, Zr, dt, conv_mol)
    untr = smew.co2_accounting_from_biogeochem(untr_bg, s, L, T, n, Zr, dt, conv_mol)
    seq = smew.co2_sequestration(tr, untr)

    expected_drawdown = _expected_net_atm_drawdown(tr_bg, untr_bg, L, dt, conv_mol)
    assert seq["cum_CO2_eff"][-1] > 0.0
    np.testing.assert_allclose(seq["cum_CO2_eff"], expected_drawdown, rtol=1e-10, atol=1e-12)

    budget_total = (
        seq["cum_CO2_eff"]
        + seq["cum_CO2_loss_uptake"]
        + seq["cum_CO2_loss_precip"]
        + seq["cum_CO2_loss_CEC"]
        + seq["cum_CO2_loss_speciation"]
        + seq["cum_CO2_loss_soil_CO2"]
    )
    assert seq["cum_CO2_pot"][-1] > 0.0
    np.testing.assert_allclose(seq["cum_CO2_pot"], budget_total, rtol=1e-8, atol=1e-10)


def test_delayed_application_nonlinear_ssa():
    # Before rock application (i < tt_app), _wetness_SA must not be called on empty PSDs,
    # wet_f must stay 0, and weathering must begin at i == tt_app.
    pore_d, pore_pdf = smew.soil_pore_pdf("loam", "ding2016", 50)
    tr_bg, untr_bg, s, L, T, n, Zr, dt, conv_mol = _run_pair(
        duration_days=5,
        dt=1.0 / 24.0,
        M_rock_in=2000.0,
        t_app=2.0,  # tt_app = 48
        keyword_ssa="nonlinear",
        pore_d_in=pore_d,
        pore_pdf_in=pore_pdf,
    )
    tt_app = 48
    np.testing.assert_array_equal(tr_bg["wet_f"][:tt_app], 0.0)
    assert np.all(tr_bg["wet_f"][tt_app:] > 0.0)
    np.testing.assert_array_equal(tr_bg["EW"][:, :tt_app], 0.0)
    assert tr_bg["EW"][0, tt_app] > 0.0

    tr = smew.co2_accounting_from_biogeochem(tr_bg, s, L, T, n, Zr, dt, conv_mol)
    untr = smew.co2_accounting_from_biogeochem(untr_bg, s, L, T, n, Zr, dt, conv_mol)
    seq = smew.co2_sequestration(tr, untr)
    expected_drawdown = _expected_net_atm_drawdown(tr_bg, untr_bg, L, dt, conv_mol)
    np.testing.assert_allclose(seq["cum_CO2_eff"], expected_drawdown, rtol=1e-10, atol=1e-12)


def test_frozen_edge_cases_fs_and_omega():
    # 1. Freeze spanning rock application: Omega must remain continuous across i <= tt_app
    #    and wet_f must remain 0 before application.
    tr_bg, _, _, _, _, _, _, _, _ = _run_pair(
        duration_days=10,
        dt=1.0 / 24.0,
        M_rock_in=2000.0,
        freeze_slice=slice(48, 120),
        t_app=3.0,  # tt_app = 72, inside freeze_slice
        Si_in=10.0,
    )
    assert tr_bg["Omega"][0, 0] > 0.0
    assert tr_bg["Omega"][0, 48] > 0.0
    np.testing.assert_allclose(tr_bg["Omega"][0, 48:121], tr_bg["Omega"][0, 48], rtol=1e-14)
    np.testing.assert_array_equal(tr_bg["wet_f"][:72], 0.0)

    # 2. Freeze starting at t = 0: Omega[:, 0] must be populated and carried through the freeze.
    tr_f0, _, _, _, _, _, _, _, _ = _run_pair(
        duration_days=5,
        dt=1.0 / 24.0,
        M_rock_in=2000.0,
        freeze_slice=slice(0, 48),
        Si_in=10.0,
        tau_OC=1000.0,
    )
    assert tr_f0["Omega"][0, 0] > 0.0
    np.testing.assert_allclose(tr_f0["Omega"][0, :49], tr_f0["Omega"][0, 0], rtol=1e-14)

    # 3. Freeze continuing through the final timestep: Fs[-1] must be populated
    #    and follow the same exponential relaxation as earlier frozen steps.
    tr_end, untr_end, s, L, T, n, Zr, dt, conv_mol = _run_pair(
        duration_days=6,
        dt=1.0 / 24.0,
        M_rock_in=2000.0,
        freeze_slice=slice(96, None),
    )
    assert tr_end["Fs"][-1] > 0.0
    air_vol = n * Zr * (1.0 - s[-1]) * 1000.0
    k_diff = (tr_end["D"][-1] / tr_end["Z_CO2"] * 1000.0) / air_vol
    co2_air_next = tr_end["CO2_atm"] + (tr_end["CO2_air"][-1] - tr_end["CO2_atm"]) * np.exp(-k_diff * dt)
    expected_fs_last = air_vol * (tr_end["CO2_air"][-1] - co2_air_next) / dt
    assert tr_end["Fs"][-1] == pytest.approx(expected_fs_last, rel=1e-14)
    assert tr_end["Fs"][-1] / tr_end["Fs"][-2] == pytest.approx(
        tr_end["Fs"][-2] / tr_end["Fs"][-3], rel=1e-12
    )

    tr = smew.co2_accounting_from_biogeochem(tr_end, s, L, T, n, Zr, dt, conv_mol)
    untr = smew.co2_accounting_from_biogeochem(untr_end, s, L, T, n, Zr, dt, conv_mol)
    seq = smew.co2_sequestration(tr, untr)
    expected_drawdown = _expected_net_atm_drawdown(tr_end, untr_end, L, dt, conv_mol)
    np.testing.assert_allclose(seq["cum_CO2_eff"], expected_drawdown, rtol=1e-10, atol=1e-12)


def test_mgco3_precipitation_in_stocks_and_losses():
    # High pH + high Mg + fine forsterite dose triggers active MgCO3 precipitation.
    tr_bg, untr_bg, s, L, T, n, Zr, dt, conv_mol = _run_pair(
        duration_days=10,
        dt=1.0 / 48.0,
        pH_in=8.2,
        M_rock_in=50000.0,
        minerals=("forsterite",),
        rock_f_in=(1.0,),
        d_in=(5e-6, 10e-6, 20e-6),
        f_CEC_in=(0.05, 0.85, 0.05, 0.04, 0.0, 0.01),
        co2_multiple=20.0,
        temp_mean=25.0,
        rain_daily=0.0,
        ET0_daily=0.002,
        keyword_wb=0,
    )
    assert np.max(tr_bg["MgCO3"]) > 0.0
    assert tr_bg["MgCO3"][-1] > untr_bg["MgCO3"][-1]

    tr = smew.co2_accounting_from_biogeochem(tr_bg, s, L, T, n, Zr, dt, conv_mol)
    untr = smew.co2_accounting_from_biogeochem(untr_bg, s, L, T, n, Zr, dt, conv_mol)
    seq = smew.co2_sequestration(tr, untr)

    factor = MM_CO2 / conv_mol
    np.testing.assert_allclose(
        tr["IC_stock"],
        factor * (tr_bg["IC_tot"] + tr_bg["CaCO3"] + tr_bg["MgCO3"]),
        rtol=1e-14,
    )
    np.testing.assert_allclose(
        tr["cum_CO2_precip"],
        factor * (tr_bg["CaCO3"] + tr_bg["MgCO3"]),
        rtol=1e-14,
    )
    assert seq["cum_CO2_loss_precip"][-1] > 0.0
    assert seq["cum_CO2_loss_speciation"][-1] > 0.0

    # Carbon conservation and full budget closure hold even with active MgCO3 precipitation.
    expected_drawdown = _expected_net_atm_drawdown(tr_bg, untr_bg, L, dt, conv_mol)
    np.testing.assert_allclose(seq["cum_CO2_eff"], expected_drawdown, rtol=1e-10, atol=1e-12)
    budget_total = (
        seq["cum_CO2_eff"]
        + seq["cum_CO2_loss_uptake"]
        + seq["cum_CO2_loss_precip"]
        + seq["cum_CO2_loss_CEC"]
        + seq["cum_CO2_loss_speciation"]
        + seq["cum_CO2_loss_soil_CO2"]
    )
    np.testing.assert_allclose(seq["cum_CO2_pot"], budget_total, rtol=1e-8, atol=1e-10)


def test_single_run_acidic_uptake_and_initial_stock_baselines():
    # When Alk < 0 (acidic soil), single-run passive alkalinity uptake (T * Alk) is negative
    # (transpiration removes net acidity), while stock-anchored cumulatives start at 0.
    tr_bg, untr_bg, s, L, T, n, Zr, dt, conv_mol = _run_pair(
        duration_days=3,
        dt=1.0 / 24.0,
        pH_in=4.5,
        M_rock_in=2000.0,
        minerals=("forsterite",),
        rock_f_in=(1.0,),
        v_init=3000.0,
        k_v=3000.0,
        rain_daily=0.008,
        ET0_daily=0.008,
    )
    assert np.any(untr_bg["Alk"] < 0.0)
    tr = smew.co2_accounting_from_biogeochem(tr_bg, s, L, T, n, Zr, dt, conv_mol)
    untr = smew.co2_accounting_from_biogeochem(untr_bg, s, L, T, n, Zr, dt, conv_mol)
    seq = smew.co2_sequestration(tr, untr)
    assert np.any(untr["CO2_uptake"] < 0.0)
    assert untr["cum_CO2_uptake_passive"][-1] < 0.0
    assert seq["cum_CO2_loss_uptake_passive"][-1] > 0.0
    # At acidic pH, proton neutralization produces a positive speciation loss.
    assert seq["cum_CO2_loss_speciation"][-1] > 0.0

    # Synthetic check for stock-anchored cumulatives starting at 0 with non-zero initial stocks.
    inputs = _synthetic_inputs(n_t=16, n_min=2)
    res = smew.co2_accounting(**inputs)
    assert res["cum_CO2_precip"][0] == 0.0
    assert res["cum_CO2eq_in_CEC"][0] == 0.0
    assert res["cum_CO2eq_speciation"][0] == 0.0
    assert res["cum_CO2_soil_CO2"][0] == 0.0
    factor = MM_CO2 / inputs["conv_mol"]
    carb = inputs["CaCO3"] + inputs["MgCO3"]
    np.testing.assert_allclose(res["cum_CO2_precip"], factor * (carb - carb[0]), rtol=1e-14)
    np.testing.assert_allclose(res["cum_CO2eq_in_CEC"], factor * (inputs["R_alk"] - inputs["R_alk"][0]), rtol=1e-14)
    np.testing.assert_allclose(res["IC_stock"], factor * (inputs["IC_tot"] + carb), rtol=1e-14)


def test_passive_transpiration_uptake_without_active_uptake():
    # Constant biomass (v_init == k_v) implies delta_v == 0, so UP_Ca == UP_Mg == UP_K == 0.
    tr_bg, untr_bg, s, L, T, n, Zr, dt, conv_mol = _run_pair(
        duration_days=10,
        dt=1.0 / 24.0,
        pH_in=5.5,
        M_rock_in=2000.0,
        minerals=("forsterite",),
        rock_f_in=(1.0,),
        v_init=3000.0,
        k_v=3000.0,
        rain_daily=0.008,
        ET0_daily=0.008,
    )
    assert np.all(tr_bg["UP_Ca"] == 0.0)
    assert np.all(tr_bg["UP_Mg"] == 0.0)
    assert np.all(tr_bg["UP_K"] == 0.0)
    assert np.any(T > 0.0)

    tr = smew.co2_accounting_from_biogeochem(tr_bg, s, L, T, n, Zr, dt, conv_mol)
    untr = smew.co2_accounting_from_biogeochem(untr_bg, s, L, T, n, Zr, dt, conv_mol)
    seq = smew.co2_sequestration(tr, untr)

    np.testing.assert_array_equal(tr["cum_CO2_uptake_active"], 0.0)
    assert tr["cum_CO2_uptake_passive"][-1] > 0.0
    np.testing.assert_array_equal(tr["cum_CO2_uptake"], tr["cum_CO2_uptake_passive"])
    assert seq["cum_CO2_loss_uptake"][-1] > 0.0
    np.testing.assert_array_equal(seq["cum_CO2_loss_uptake_active"], 0.0)
    np.testing.assert_allclose(
        seq["cum_CO2_loss_uptake"],
        seq["cum_CO2_loss_uptake_passive"],
        rtol=1e-15,
    )


def test_baseline_zero_difference_and_nan_efficiency():
    _, untr_bg, s, L, T, n, Zr, dt, conv_mol = _run_pair(
        duration_days=5, dt=1.0 / 12.0, M_rock_in=0.0
    )
    untr = smew.co2_accounting_from_biogeochem(untr_bg, s, L, T, n, Zr, dt, conv_mol)
    seq = smew.co2_sequestration(untr, untr)

    for key in (
        "IC_acc",
        "CO2_eff_L",
        "cum_CO2_eff_L",
        "cum_CO2_eff",
        "cum_CO2_loss_uptake",
        "cum_CO2_loss_uptake_active",
        "cum_CO2_loss_uptake_passive",
        "cum_CO2_loss_precip",
        "cum_CO2_loss_CEC",
        "cum_CO2_loss_speciation",
        "cum_CO2_loss_soil_CO2",
        "CO2_pot",
        "cum_CO2_pot",
    ):
        np.testing.assert_array_equal(seq[key], 0.0)
    assert np.isnan(seq["CO2_efficiency"]).all()


def test_conv_mol_invariance():
    tr_1, untr_1, s1, L1, T1, n1, Zr1, dt1, _ = _run_pair(
        duration_days=5, dt=1.0 / 12.0, conv_mol=1.0
    )
    tr_6, untr_6, s6, L6, T6, n6, Zr6, dt6, _ = _run_pair(
        duration_days=5, dt=1.0 / 12.0, conv_mol=1e6
    )
    acc_1 = smew.co2_accounting_from_biogeochem(tr_1, s1, L1, T1, n1, Zr1, dt1, 1.0)
    acc_6 = smew.co2_accounting_from_biogeochem(tr_6, s6, L6, T6, n6, Zr6, dt6, 1e6)
    for key in acc_1:
        np.testing.assert_allclose(acc_1[key], acc_6[key], rtol=1e-10, atol=1e-12, err_msg=key)

    seq_1 = smew.co2_sequestration(
        acc_1, smew.co2_accounting_from_biogeochem(untr_1, s1, L1, T1, n1, Zr1, dt1, 1.0)
    )
    seq_6 = smew.co2_sequestration(
        acc_6, smew.co2_accounting_from_biogeochem(untr_6, s6, L6, T6, n6, Zr6, dt6, 1e6)
    )
    for key in seq_1:
        np.testing.assert_allclose(
            seq_1[key], seq_6[key], rtol=1e-9, atol=1e-12, equal_nan=True, err_msg=key
        )


def _synthetic_inputs(n_t=100, n_min=2):
    rng = np.random.default_rng(42)
    EW = rng.uniform(0.0, 5.0, size=(n_min, n_t))
    min_st = np.array(
        [
            [1.0, 0.0, 0.0, 0.0, 0.0, 1.0],
            [0.0, 2.0, 0.25, 0.75, 1.0, 1.0],
        ][:n_min],
        dtype=np.float64,
    )
    s = rng.uniform(0.3, 0.8, size=n_t)
    L = rng.uniform(0.0, 0.02, size=n_t)
    T = rng.uniform(0.0, 0.01, size=n_t)
    DIC = rng.uniform(100.0, 500.0, size=n_t)
    CO2_w = rng.uniform(10.0, 80.0, size=n_t)
    Alk = rng.uniform(-50.0, 500.0, size=n_t)
    IC_tot = rng.uniform(1e3, 1e4, size=n_t)
    CaCO3 = rng.uniform(10.0, 200.0, size=n_t)
    MgCO3 = rng.uniform(5.0, 100.0, size=n_t)
    R_alk = rng.uniform(5e3, 5e4, size=n_t)
    UP_Ca = rng.uniform(0.0, 1.0, size=n_t)
    UP_Mg = rng.uniform(0.0, 0.5, size=n_t)
    UP_K = rng.uniform(0.0, 2.0, size=n_t)
    return dict(
        EW=EW,
        min_st=min_st,
        s=s,
        L=L,
        T=T,
        DIC=DIC,
        CO2_w=CO2_w,
        Alk=Alk,
        IC_tot=IC_tot,
        CaCO3=CaCO3,
        MgCO3=MgCO3,
        R_alk=R_alk,
        UP_Ca=UP_Ca,
        UP_Mg=UP_Mg,
        UP_K=UP_K,
        n=0.451,
        Zr=0.3,
        dt=1.0 / 24.0,
        conv_mol=1e6,
    )


def test_python_fallback_matches_compiled():
    inputs = _synthetic_inputs(n_t=64, n_min=2)
    compiled = smew.co2_accounting(**inputs)

    script = (
        "import numpy as np, smew\n"
        "data = np.load(r'{path}')\n"
        "res = smew.co2_accounting("
        "data['EW'], data['min_st'], data['s'], data['L'], data['T'], "
        "data['DIC'], data['CO2_w'], data['Alk'], "
        "data['IC_tot'], data['CaCO3'], data['MgCO3'], data['R_alk'], "
        "data['UP_Ca'], data['UP_Mg'], data['UP_K'], "
        "float(data['n']), float(data['Zr']), float(data['dt']), float(data['conv_mol']))\n"
        "np.savez(r'{out}', **res)\n"
    )

    with tempfile.TemporaryDirectory() as tmp:
        in_path = Path(tmp) / "in.npz"
        out_path = Path(tmp) / "out.npz"
        np.savez(in_path, **inputs)
        proc = subprocess.run(
            [sys.executable, "-c", script.format(path=in_path, out=out_path)],
            env={**os.environ, "NUMBA_DISABLE_JIT": "1"},
            capture_output=True,
            text=True,
        )
        assert proc.returncode == 0, proc.stdout + proc.stderr
        with np.load(out_path) as py_res:
            assert set(py_res.files) == set(compiled.keys())
            for key in compiled:
                np.testing.assert_allclose(compiled[key], py_res[key], rtol=1e-14, atol=1e-15)


def test_concurrent_threads_nogil():
    base = _synthetic_inputs(n_t=200, n_min=2)
    expected = smew.co2_accounting(**base)

    def worker(scale):
        scaled = {**base, "EW": base["EW"] * scale}
        res = smew.co2_accounting(**scaled)
        return scale, res

    scales = [1.0, 2.0, 0.5, 3.0, 1.5, 0.25, 4.0, 0.75]
    with ThreadPoolExecutor(max_workers=4) as pool:
        results = list(pool.map(worker, scales))

    for scale, res in results:
        np.testing.assert_allclose(res["cum_CO2_pot"], expected["cum_CO2_pot"] * scale, rtol=1e-14)
        np.testing.assert_array_equal(res["cum_CO2_leach"], expected["cum_CO2_leach"])


@pytest.mark.parametrize(
    "override,match",
    [
        ({"n": 0.0}, "n must be"),
        ({"n": 1.2}, "n must be"),
        ({"n": np.nan}, "n must be"),
        ({"Zr": 0.0}, "Zr must be"),
        ({"Zr": -0.3}, "Zr must be"),
        ({"Zr": np.inf}, "Zr must be"),
        ({"dt": 0.0}, "dt"),
        ({"dt": -1.0}, "dt"),
        ({"dt": np.nan}, "dt"),
        ({"conv_mol": 0.0}, "conv_mol"),
        ({"conv_mol": -1e6}, "conv_mol"),
        ({"conv_mol": np.inf}, "conv_mol"),
        ({"min_st": np.zeros((2, 5))}, "min_st"),
        ({"min_st": np.zeros((1, 6))}, "min_st"),
        ({"s": np.zeros(10)}, "1D input series"),
        ({"L": np.zeros(10)}, "1D input series"),
        ({"Alk": np.zeros(10)}, "1D input series"),
        ({"CO2_w": np.zeros(10)}, "1D input series"),
        ({"R_alk": np.zeros(10)}, "1D input series"),
        ({"EW": np.zeros(100)}, "EW must be 2D"),
        ({"L": np.zeros((2, 50))}, "L must be 1D"),
        ({"R_alk": np.zeros((2, 50))}, "R_alk must be 1D"),
        ({"Alk": np.zeros((2, 50))}, "Alk must be 1D"),
    ],
)
def test_invalid_inputs_raise_smew_error(override, match):
    inputs = {**_synthetic_inputs(n_t=100, n_min=2), **override}
    with pytest.raises(smew.SMEWError, match=match) as caught:
        smew.co2_accounting(**inputs)
    assert caught.value.code == smew.ErrorCode.CO2_INVALID_INPUT
    assert isinstance(caught.value, ValueError)


def test_empty_series_raises_smew_error():
    inputs = _synthetic_inputs(n_t=0, n_min=2)
    with pytest.raises(smew.SMEWError, match="at least one timestep") as caught:
        smew.co2_accounting(**inputs)
    assert caught.value.code == smew.ErrorCode.CO2_INVALID_INPUT
    assert isinstance(caught.value, ValueError)


@njit(nogil=True)
def _parent_co2(
    EW, min_st, s, L, T, DIC, CO2_w, Alk,
    IC_tot, CaCO3, MgCO3, R_alk, UP_Ca, UP_Mg, UP_K, n, Zr, dt, conv_mol,
):
    owned = L.copy()
    result, code, message = smew.co2_accounting_numba(
        EW, min_st, s, owned, T, DIC, CO2_w, Alk,
        IC_tot, CaCO3, MgCO3, R_alk, UP_Ca, UP_Mg, UP_K, n, Zr, dt, conv_mol,
    )
    if code != smew.ErrorCode.OK:
        return None, code, message
    return result, code, message


def test_numba_caller_propagates_error_without_raising():
    inputs = _synthetic_inputs(n_t=16, n_min=2)
    result, code, message = _parent_co2(
        inputs["EW"],
        inputs["min_st"],
        inputs["s"],
        inputs["L"],
        inputs["T"],
        inputs["DIC"],
        inputs["CO2_w"],
        inputs["Alk"],
        inputs["IC_tot"],
        inputs["CaCO3"],
        inputs["MgCO3"],
        inputs["R_alk"],
        inputs["UP_Ca"],
        inputs["UP_Mg"],
        inputs["UP_K"],
        inputs["n"],
        inputs["Zr"],
        -1.0,
        inputs["conv_mol"],
    )
    assert result is None
    assert code == smew.ErrorCode.CO2_INVALID_INPUT
    assert "dt" in message


@pytest.mark.skipif(config.DISABLE_JIT or not config.NRT_STATS, reason="Requires compiled NRT allocation counters")
@pytest.mark.parametrize("dt", [-1.0, 1.0 / 24.0])
def test_compiled_parent_releases_arrays_on_success_and_failure(dt):
    inputs = _synthetic_inputs(n_t=16, n_min=2)

    def call():
        _, code, message = _parent_co2(
            inputs["EW"],
            inputs["min_st"],
            inputs["s"],
            inputs["L"],
            inputs["T"],
            inputs["DIC"],
            inputs["CO2_w"],
            inputs["Alk"],
            inputs["IC_tot"],
            inputs["CaCO3"],
            inputs["MgCO3"],
            inputs["R_alk"],
            inputs["UP_Ca"],
            inputs["UP_Mg"],
            inputs["UP_K"],
            inputs["n"],
            inputs["Zr"],
            dt,
            inputs["conv_mol"],
        )
        smew.raise_for_error(code, message)

    if dt <= 0.0:
        check_released(call, ValueError, "dt", smew.ErrorCode.CO2_INVALID_INPUT)
    else:
        check_released(call)
