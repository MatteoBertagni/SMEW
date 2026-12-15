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

    CO2_air_in = co2_multiple * smew.CO2_atm(conv_mol)
    SOC_in = 0.02 * rho_soil
    _, r_het, r_aut, D = smew.respiration(
        1.0, SOC_in, CO2_air_in, 1.0, soil, s, v, k_v, Zr, temp_soil, dt, conv_mol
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
        Si_in=0.0,
        CaCO3_in=0.0,
        MgCO3_in=0.0,
        t_app=0.0,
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
    )

    tr_bg = smew.biogeochem_balance(M_rock_in=M_rock_in, **common)
    untr_bg = smew.biogeochem_balance(M_rock_in=0.0, **common)
    return tr_bg, untr_bg, s, L, T, n, Zr, dt, conv_mol


def _expected_net_atm_drawdown(tr_bg, untr_bg, s, n, Zr, dt, conv_mol):
    """Exact discrete net atmospheric CO2 drawdown in [g CO2 m-2]."""
    factor = MM_CO2 / conv_mol
    frozen = tr_bg["frozen"]
    n_t = frozen.size
    drawdown = np.zeros(n_t, dtype=np.float64)
    for i in range(1, n_t):
        if frozen[i]:
            d_fs = tr_bg["Fs"][i] - untr_bg["Fs"][i]
            # Account for any single-step moisture change on freeze onset where
            # biogeochem_balance holds DIC fixed while recomputing IC_tot with s[i].
            ds = s[i] - s[i - 1]
            d_repack = (
                ds
                * (
                    (tr_bg["DIC"][i - 1] - tr_bg["CO2_air"][i - 1])
                    - (untr_bg["DIC"][i - 1] - untr_bg["CO2_air"][i - 1])
                )
                * (n * Zr * 1000.0)
            )
            drawdown[i] = drawdown[i - 1] - d_fs * dt + d_repack
        else:
            d_fs = tr_bg["Fs"][i - 1] - untr_bg["Fs"][i - 1]
            d_adv = tr_bg["ADV"][i] - untr_bg["ADV"][i]
            drawdown[i] = drawdown[i - 1] - d_fs * dt - d_adv
    return factor * drawdown


def _cum_alk_leach_diff(tr_bg, untr_bg, L, dt, conv_mol):
    """Exact discrete cumulative alkalinity leaching difference in [g CO2 m-2]."""
    factor = MM_CO2 / conv_mol
    frozen = tr_bg["frozen"]
    n_t = frozen.size
    cum = np.zeros(n_t, dtype=np.float64)
    for i in range(1, n_t):
        if frozen[i]:
            cum[i] = cum[i - 1]
        else:
            d_alk = tr_bg["Alk"][i - 1] - untr_bg["Alk"][i - 1]
            cum[i] = cum[i - 1] + L[i - 1] * 1000.0 * d_alk * dt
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
    tr = smew.co2_accounting_from_biogeochem(tr_bg, L, T, dt, conv_mol)
    untr = smew.co2_accounting_from_biogeochem(untr_bg, L, T, dt, conv_mol)
    seq = smew.co2_sequestration(tr, untr)

    # 1. Exact discrete carbon mass conservation:
    # IC_acc + cum_CO2_eff_L == exact net atmospheric CO2 drawdown.
    expected_drawdown = _expected_net_atm_drawdown(tr_bg, untr_bg, s, n, Zr, dt, conv_mol)
    assert seq["cum_CO2_eff"][-1] > 0.0
    np.testing.assert_allclose(seq["cum_CO2_eff"], expected_drawdown, rtol=1e-10, atol=1e-12)

    # 2. Exact discrete alkalinity mass conservation:
    # cum_CO2_pot == dAlk_tot + 2*cum_CO2_loss_precip + cum_CO2_loss_uptake + dAlk_leach.
    factor = MM_CO2 / conv_mol
    d_alk_tot = factor * (tr_bg["Alk_tot"] - untr_bg["Alk_tot"])
    d_alk_leach = _cum_alk_leach_diff(tr_bg, untr_bg, L, dt, conv_mol)
    alk_sinks = (
        d_alk_tot
        + 2.0 * seq["cum_CO2_loss_precip"]
        + seq["cum_CO2_loss_uptake"]
        + d_alk_leach
    )
    assert seq["cum_CO2_pot"][-1] > 0.0
    np.testing.assert_allclose(seq["cum_CO2_pot"], alk_sinks, rtol=1e-8, atol=1e-10)

    # Consistent units: d(cum) == rate * dt on unfrozen steps, 0 on frozen steps.
    active = ~tr_bg["frozen"][1:]
    for rate_key, cum_key in (
        ("CO2_pot", "cum_CO2_pot"),
        ("CO2_leach", "cum_CO2_leach"),
        ("CO2_uptake", "cum_CO2_uptake"),
    ):
        expected_step = np.where(active, tr[rate_key][:-1] * dt, 0.0)
        np.testing.assert_allclose(np.diff(tr[cum_key]), expected_step, rtol=1e-12, atol=1e-12)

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

    tr = smew.co2_accounting_from_biogeochem(tr_bg, L, T, dt, conv_mol)
    untr = smew.co2_accounting_from_biogeochem(untr_bg, L, T, dt, conv_mol)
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

    # Carbon conservation holds even with active MgCO3 precipitation.
    expected_drawdown = _expected_net_atm_drawdown(tr_bg, untr_bg, s, n, Zr, dt, conv_mol)
    np.testing.assert_allclose(seq["cum_CO2_eff"], expected_drawdown, rtol=1e-10, atol=1e-12)


def test_passive_transpiration_uptake_without_active_uptake():
    # Constant biomass (v_init == k_v) implies delta_v == 0, so UP_Ca == UP_Mg == UP_K == 0.
    tr_bg, untr_bg, _, L, T, _, _, dt, conv_mol = _run_pair(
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

    tr = smew.co2_accounting_from_biogeochem(tr_bg, L, T, dt, conv_mol)
    untr = smew.co2_accounting_from_biogeochem(untr_bg, L, T, dt, conv_mol)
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
    _, untr_bg, _, L, T, _, _, dt, conv_mol = _run_pair(
        duration_days=5, dt=1.0 / 12.0, M_rock_in=0.0
    )
    untr = smew.co2_accounting_from_biogeochem(untr_bg, L, T, dt, conv_mol)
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
        "CO2_pot",
        "cum_CO2_pot",
    ):
        np.testing.assert_array_equal(seq[key], 0.0)
    assert np.isnan(seq["CO2_efficiency"]).all()


def test_conv_mol_invariance():
    tr_1, untr_1, _, L1, T1, _, _, dt1, _ = _run_pair(
        duration_days=5, dt=1.0 / 12.0, conv_mol=1.0
    )
    tr_6, untr_6, _, L6, T6, _, _, dt6, _ = _run_pair(
        duration_days=5, dt=1.0 / 12.0, conv_mol=1e6
    )
    acc_1 = smew.co2_accounting_from_biogeochem(tr_1, L1, T1, dt1, 1.0)
    acc_6 = smew.co2_accounting_from_biogeochem(tr_6, L6, T6, dt6, 1e6)
    for key in acc_1:
        np.testing.assert_allclose(acc_1[key], acc_6[key], rtol=1e-10, atol=1e-12, err_msg=key)

    seq_1 = smew.co2_sequestration(
        acc_1, smew.co2_accounting_from_biogeochem(untr_1, L1, T1, dt1, 1.0)
    )
    seq_6 = smew.co2_sequestration(
        acc_6, smew.co2_accounting_from_biogeochem(untr_6, L6, T6, dt6, 1e6)
    )
    for key in seq_1:
        np.testing.assert_allclose(
            seq_1[key], seq_6[key], rtol=1e-9, atol=1e-12, equal_nan=True, err_msg=key
        )


def _synthetic_inputs(n_t=100, n_min=2, with_frozen=True):
    rng = np.random.default_rng(42)
    EW = rng.uniform(0.0, 5.0, size=(n_min, n_t))
    min_st = np.array(
        [
            [1.0, 0.0, 0.0, 0.0, 0.0, 1.0],
            [0.0, 2.0, 0.25, 0.75, 1.0, 1.0],
        ][:n_min],
        dtype=np.float64,
    )
    L = rng.uniform(0.0, 0.02, size=n_t)
    T = rng.uniform(0.0, 0.01, size=n_t)
    DIC = rng.uniform(100.0, 500.0, size=n_t)
    Alk = rng.uniform(50.0, 400.0, size=n_t)
    IC_tot = rng.uniform(1e3, 1e4, size=n_t)
    CaCO3 = rng.uniform(0.0, 200.0, size=n_t)
    MgCO3 = rng.uniform(0.0, 100.0, size=n_t)
    UP_Ca = rng.uniform(0.0, 1.0, size=n_t)
    UP_Mg = rng.uniform(0.0, 0.5, size=n_t)
    UP_K = rng.uniform(0.0, 2.0, size=n_t)
    if with_frozen:
        frozen = np.zeros(n_t, dtype=np.bool_)
        frozen[20:35] = True
    else:
        frozen = None
    return dict(
        EW=EW,
        min_st=min_st,
        L=L,
        T=T,
        DIC=DIC,
        Alk=Alk,
        IC_tot=IC_tot,
        CaCO3=CaCO3,
        MgCO3=MgCO3,
        UP_Ca=UP_Ca,
        UP_Mg=UP_Mg,
        UP_K=UP_K,
        dt=1.0 / 24.0,
        conv_mol=1e6,
        frozen=frozen,
    )


def test_python_fallback_matches_compiled():
    inputs = _synthetic_inputs(n_t=64, n_min=2, with_frozen=True)
    compiled = smew.co2_accounting(**inputs)

    script = (
        "import numpy as np, smew\n"
        "data = np.load(r'{path}')\n"
        "res = smew.co2_accounting("
        "data['EW'], data['min_st'], data['L'], data['T'], data['DIC'], data['Alk'], "
        "data['IC_tot'], data['CaCO3'], data['MgCO3'], data['UP_Ca'], data['UP_Mg'], "
        "data['UP_K'], float(data['dt']), float(data['conv_mol']), data['frozen'])\n"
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
    base = _synthetic_inputs(n_t=200, n_min=2, with_frozen=True)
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
        ({"dt": 0.0}, "dt"),
        ({"dt": -1.0}, "dt"),
        ({"dt": np.nan}, "dt"),
        ({"conv_mol": 0.0}, "conv_mol"),
        ({"conv_mol": -1e6}, "conv_mol"),
        ({"conv_mol": np.inf}, "conv_mol"),
        ({"min_st": np.zeros((2, 5))}, "min_st"),
        ({"min_st": np.zeros((1, 6))}, "min_st"),
        ({"L": np.zeros(10)}, "1D input series"),
        ({"frozen": np.zeros(10, dtype=np.bool_)}, "frozen"),
        ({"EW": np.zeros(100)}, "EW must be 2D"),
        ({"L": np.zeros((2, 50))}, "L must be 1D"),
        ({"frozen": np.zeros((2, 50), dtype=np.bool_)}, "frozen must be 1D"),
    ],
)
def test_invalid_inputs_raise_smew_error(override, match):
    inputs = {**_synthetic_inputs(n_t=100, n_min=2, with_frozen=True), **override}
    with pytest.raises(smew.SMEWError, match=match) as caught:
        smew.co2_accounting(**inputs)
    assert caught.value.code == smew.ErrorCode.CO2_INVALID_INPUT
    assert isinstance(caught.value, ValueError)


@njit(nogil=True)
def _parent_co2(EW, min_st, L, T, DIC, Alk, IC_tot, CaCO3, MgCO3, UP_Ca, UP_Mg, UP_K, dt, conv_mol, frozen):
    owned = L.copy()
    result, code, message = smew.co2_accounting_numba(
        EW, min_st, owned, T, DIC, Alk, IC_tot, CaCO3, MgCO3, UP_Ca, UP_Mg, UP_K, dt, conv_mol, frozen
    )
    if code != smew.ErrorCode.OK:
        return None, code, message
    return result, code, message


def test_numba_caller_propagates_error_without_raising():
    inputs = _synthetic_inputs(n_t=16, n_min=2, with_frozen=True)
    result, code, message = _parent_co2(
        inputs["EW"],
        inputs["min_st"],
        inputs["L"],
        inputs["T"],
        inputs["DIC"],
        inputs["Alk"],
        inputs["IC_tot"],
        inputs["CaCO3"],
        inputs["MgCO3"],
        inputs["UP_Ca"],
        inputs["UP_Mg"],
        inputs["UP_K"],
        -1.0,
        inputs["conv_mol"],
        inputs["frozen"],
    )
    assert result is None
    assert code == smew.ErrorCode.CO2_INVALID_INPUT
    assert "dt" in message


@pytest.mark.skipif(config.DISABLE_JIT or not config.NRT_STATS, reason="Requires compiled NRT allocation counters")
@pytest.mark.parametrize("dt", [-1.0, 1.0 / 24.0])
def test_compiled_parent_releases_arrays_on_success_and_failure(dt):
    inputs = _synthetic_inputs(n_t=16, n_min=2, with_frozen=True)

    def call():
        _, code, message = _parent_co2(
            inputs["EW"],
            inputs["min_st"],
            inputs["L"],
            inputs["T"],
            inputs["DIC"],
            inputs["Alk"],
            inputs["IC_tot"],
            inputs["CaCO3"],
            inputs["MgCO3"],
            inputs["UP_Ca"],
            inputs["UP_Mg"],
            inputs["UP_K"],
            dt,
            inputs["conv_mol"],
            inputs["frozen"],
        )
        smew.raise_for_error(code, message)

    if dt <= 0.0:
        check_released(call, ValueError, "dt", smew.ErrorCode.CO2_INVALID_INPUT)
    else:
        check_released(call)
