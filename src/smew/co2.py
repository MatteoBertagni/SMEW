# SPDX-License-Identifier: AGPL-3.0-only
"""Native-resolution CO2 sequestration accounting."""

from collections.abc import Mapping
from typing import Any

import numpy as np
from numpy.typing import ArrayLike, NDArray

from smew._utils import _njit
from smew.errors import ErrorCode, _float_text, raise_for_error

# Molar mass of CO2 [g mol-1], consistent with integer molar masses in smew.constants.MM.
MM_CO2 = 44.0

_POT_KEYS = (
    "CO2_pot_Ca",
    "CO2_pot_Mg",
    "CO2_pot_K",
    "CO2_pot_Na",
    "CO2_pot",
    "cum_CO2_pot_Ca",
    "cum_CO2_pot_Mg",
    "cum_CO2_pot_K",
    "cum_CO2_pot_Na",
    "cum_CO2_pot",
)


@_njit
def _co2_accounting(
    EW: NDArray[np.float64],
    min_st: NDArray[np.float64],
    L: NDArray[np.float64],
    T: NDArray[np.float64],
    DIC: NDArray[np.float64],
    Ca: NDArray[np.float64],
    Mg: NDArray[np.float64],
    K: NDArray[np.float64],
    Na: NDArray[np.float64],
    IC_tot: NDArray[np.float64],
    CaCO3: NDArray[np.float64],
    MgCO3: NDArray[np.float64],
    R_alk: NDArray[np.float64],
    UP_Ca: NDArray[np.float64],
    UP_Mg: NDArray[np.float64],
    UP_K: NDArray[np.float64],
    dt: float,
    conv_mol: float,
) -> tuple[tuple[tuple[str, NDArray[np.float64]], ...] | None, int, str]:
    """Return (result pairs or None, error_code, error_message).

    Integrates single-run CO2 fluxes with left-endpoint Euler stepping matching
    :func:`smew.biogeochem_balance`. Array inputs must be contiguous float64
    (2D for ``EW`` and ``min_st``, 1D for time series).
    """
    # Validate scalar parameters and array lengths.
    if not np.isfinite(dt) or dt <= 0.0:
        return None, ErrorCode.CO2_INVALID_INPUT.value, (
            "co2_accounting: dt must be finite and positive; dt=" + _float_text(dt)
        )
    if not np.isfinite(conv_mol) or conv_mol <= 0.0:
        return None, ErrorCode.CO2_INVALID_INPUT.value, (
            "co2_accounting: conv_mol must be finite and positive; conv_mol="
            + _float_text(conv_mol)
        )

    n_min, n_t = EW.shape
    if n_t < 1:
        return None, ErrorCode.CO2_INVALID_INPUT.value, (
            "co2_accounting: input series must have at least one timestep; got n_t="
            + str(n_t)
        )
    if min_st.shape[0] != n_min or min_st.shape[1] != 6:
        return None, ErrorCode.CO2_INVALID_INPUT.value, (
            "co2_accounting: min_st must have shape ("
            + str(n_min) + ", 6); got ("
            + str(min_st.shape[0]) + ", " + str(min_st.shape[1]) + ")"
        )
    if (
        L.shape[0] != n_t
        or T.shape[0] != n_t
        or DIC.shape[0] != n_t
        or Ca.shape[0] != n_t
        or Mg.shape[0] != n_t
        or K.shape[0] != n_t
        or Na.shape[0] != n_t
        or IC_tot.shape[0] != n_t
        or CaCO3.shape[0] != n_t
        or MgCO3.shape[0] != n_t
        or R_alk.shape[0] != n_t
        or UP_Ca.shape[0] != n_t
        or UP_Mg.shape[0] != n_t
        or UP_K.shape[0] != n_t
    ):
        return None, ErrorCode.CO2_INVALID_INPUT.value, (
            "co2_accounting: all 1D input series must match EW.shape[1] ("
            + str(n_t) + ")"
        )

    conv_mol_to_g_co2 = MM_CO2 / conv_mol  # factor to go from conv mol to g CO2

    # Preallocate output arrays (rates in [g CO2 m-2 d-1], stocks/cumulatives in [g CO2 m-2]).
    CO2_pot_Ca = np.empty(n_t, dtype=np.float64)
    CO2_pot_Mg = np.empty(n_t, dtype=np.float64)
    CO2_pot_K = np.empty(n_t, dtype=np.float64)
    CO2_pot_Na = np.empty(n_t, dtype=np.float64)
    CO2_pot = np.empty(n_t, dtype=np.float64)

    cum_CO2_pot_Ca = np.empty(n_t, dtype=np.float64)
    cum_CO2_pot_Mg = np.empty(n_t, dtype=np.float64)
    cum_CO2_pot_K = np.empty(n_t, dtype=np.float64)
    cum_CO2_pot_Na = np.empty(n_t, dtype=np.float64)
    cum_CO2_pot = np.empty(n_t, dtype=np.float64)

    IC_stock = np.empty(n_t, dtype=np.float64)
    cum_CO2_precip = np.empty(n_t, dtype=np.float64)
    cum_CO2eq_in_CEC = np.empty(n_t, dtype=np.float64)

    CO2_leach = np.empty(n_t, dtype=np.float64)
    cum_CO2_leach = np.empty(n_t, dtype=np.float64)

    CO2_uptake = np.empty(n_t, dtype=np.float64)
    cum_CO2_uptake = np.empty(n_t, dtype=np.float64)
    cum_CO2_uptake_active = np.empty(n_t, dtype=np.float64)
    cum_CO2_uptake_passive = np.empty(n_t, dtype=np.float64)

    # Cumulative CO2 sums [g CO2 m-2] up to step i (using fluxes from 0..i-1, so 0 at i = 0).
    acc_pot_ca = 0.0  # Accumulated potential CO2 capture from Ca weathering
    acc_pot_mg = 0.0
    acc_pot_k = 0.0
    acc_pot_na = 0.0
    acc_leach = 0.0  # Accumulated CO2 leached
    acc_up_act = 0.0  # Accumulated CO2-equivalent active plant uptake
    acc_up_pas = 0.0  # Accumulated CO2-equivalent passive plant uptake

    carb0 = CaCO3[0] + MgCO3[0]  # initial solid carbonates [mol-conv m-2]
    r_alk0 = R_alk[0]  # initial CEC base-cation alkalinity reserve [mol_c-conv m-2]

    for i in range(n_t):
        # 1. Weathering potential: mineral cation release [mol-conv m-2 d-1] -> CO2 rate [g CO2 m-2 d-1].
        # min_st columns 0..3 hold Ca, Mg, K, Na stoichiometries [-].
        ca_release = 0.0
        mg_release = 0.0
        k_release = 0.0
        na_release = 0.0
        # Sum cation release [mol-conv m-2 d-1] across all minerals.
        for m in range(n_min):
            ew_mi = EW[m, i]  # [mol-conv m-2 d-1]
            ca_release += min_st[m, 0] * ew_mi
            mg_release += min_st[m, 1] * ew_mi
            k_release += min_st[m, 2] * ew_mi
            na_release += min_st[m, 3] * ew_mi

        # Convert cation release to CO2 potential rate [g CO2 m-2 d-1].
        pot_ca = conv_mol_to_g_co2 * 2.0 * ca_release
        pot_mg = conv_mol_to_g_co2 * 2.0 * mg_release
        pot_k = conv_mol_to_g_co2 * k_release
        pot_na = conv_mol_to_g_co2 * na_release
        CO2_pot_Ca[i] = pot_ca
        CO2_pot_Mg[i] = pot_mg
        CO2_pot_K[i] = pot_k
        CO2_pot_Na[i] = pot_na
        CO2_pot[i] = pot_ca + pot_mg + pot_k + pot_na

        # Cumulative potential [g CO2 m-2] at i stores the integral over 0..i-1 (0 at i = 0),
        # matching biogeochem_balance's left-endpoint Euler stepping.
        cum_CO2_pot_Ca[i] = acc_pot_ca
        cum_CO2_pot_Mg[i] = acc_pot_mg
        cum_CO2_pot_K[i] = acc_pot_k
        cum_CO2_pot_Na[i] = acc_pot_na
        cum_CO2_pot[i] = acc_pot_ca + acc_pot_mg + acc_pot_k + acc_pot_na
        acc_pot_ca += pot_ca * dt
        acc_pot_mg += pot_mg * dt
        acc_pot_k += pot_k * dt
        acc_pot_na += pot_na * dt

        # 2. Soil inorganic carbon stock and cumulative net carbonate precipitation [mol-conv m-2] -> [g CO2 m-2].
        carb = CaCO3[i] + MgCO3[i]  # [mol-conv m-2]
        IC_stock[i] = conv_mol_to_g_co2 * (IC_tot[i] + carb)  # [g CO2 m-2]
        cum_CO2_precip[i] = conv_mol_to_g_co2 * (carb - carb0)  # [g CO2 m-2]

        # 3. DIC leaching: 1000 [L m-3] converts [m d-1] * [mol-conv L-1] -> [mol-conv m-2 d-1].
        leach = conv_mol_to_g_co2 * L[i] * DIC[i] * 1000.0  # [g CO2 m-2 d-1]
        CO2_leach[i] = leach
        cum_CO2_leach[i] = acc_leach  # [g CO2 m-2]
        acc_leach += leach * dt

        # 4. Active and passive plant base-cation uptake [g CO2 m-2 d-1] -> cumulative [g CO2 m-2].
        # Passive uptake uses 1000 [L m-3] to convert T [m d-1] * cation charge [mol_c-conv L-1].
        up_act = conv_mol_to_g_co2 * (2.0 * (UP_Ca[i] + UP_Mg[i]) + UP_K[i])  # [g CO2 m-2 d-1]
        up_pas = conv_mol_to_g_co2 * T[i] * 1000.0 * (2.0 * (Ca[i] + Mg[i]) + K[i] + Na[i])  # [g CO2 m-2 d-1]
        CO2_uptake[i] = up_act + up_pas
        cum_CO2_uptake_active[i] = acc_up_act  # [g CO2 m-2]
        cum_CO2_uptake_passive[i] = acc_up_pas  # [g CO2 m-2]
        cum_CO2_uptake[i] = acc_up_act + acc_up_pas
        acc_up_act += up_act * dt
        acc_up_pas += up_pas * dt

        # 5. CEC base-cation alkalinity reserve [mol_c-conv m-2] -> cumulative net retention [g CO2 m-2].
        cum_CO2eq_in_CEC[i] = conv_mol_to_g_co2 * (R_alk[i] - r_alk0)

    return (
        ("CO2_pot_Ca", CO2_pot_Ca),
        ("CO2_pot_Mg", CO2_pot_Mg),
        ("CO2_pot_K", CO2_pot_K),
        ("CO2_pot_Na", CO2_pot_Na),
        ("CO2_pot", CO2_pot),
        ("cum_CO2_pot_Ca", cum_CO2_pot_Ca),
        ("cum_CO2_pot_Mg", cum_CO2_pot_Mg),
        ("cum_CO2_pot_K", cum_CO2_pot_K),
        ("cum_CO2_pot_Na", cum_CO2_pot_Na),
        ("cum_CO2_pot", cum_CO2_pot),
        ("IC_stock", IC_stock),
        ("cum_CO2_precip", cum_CO2_precip),
        ("cum_CO2eq_in_CEC", cum_CO2eq_in_CEC),
        ("CO2_leach", CO2_leach),
        ("cum_CO2_leach", cum_CO2_leach),
        ("CO2_uptake", CO2_uptake),
        ("cum_CO2_uptake", cum_CO2_uptake),
        ("cum_CO2_uptake_active", cum_CO2_uptake_active),
        ("cum_CO2_uptake_passive", cum_CO2_uptake_passive),
    ), 0, ""


co2_accounting_numba = _co2_accounting


def co2_accounting(
    EW: ArrayLike,
    min_st: ArrayLike,
    L: ArrayLike,
    T: ArrayLike,
    DIC: ArrayLike,
    Ca: ArrayLike,
    Mg: ArrayLike,
    K: ArrayLike,
    Na: ArrayLike,
    IC_tot: ArrayLike,
    CaCO3: ArrayLike,
    MgCO3: ArrayLike,
    R_alk: ArrayLike,
    UP_Ca: ArrayLike,
    UP_Mg: ArrayLike,
    UP_K: ArrayLike,
    dt: float,
    conv_mol: float,
) -> dict[str, NDArray[np.float64]]:
    """Compute gross single-run CO2 rates [g CO2 m-2 d-1], stocks and cumulatives [g CO2 m-2].

    :param EW: Mineral dissolution fluxes, shape ``(n_minerals, n_t)`` [mol-conv m-2 d-1].
    :param min_st: Mineral stoichiometries ``[Ca, Mg, K, Na, Al, Si]``, shape ``(n_minerals, 6)`` [-].
    :param L: Soil water leaching rate [m d-1].
    :param T: Plant transpiration rate [m d-1].
    :param DIC: Dissolved inorganic carbon concentration [mol-conv L-1].
    :param Ca: Dissolved calcium concentration [mol-conv L-1].
    :param Mg: Dissolved magnesium concentration [mol-conv L-1].
    :param K: Dissolved potassium concentration [mol-conv L-1].
    :param Na: Dissolved sodium concentration [mol-conv L-1].
    :param IC_tot: Dissolved and gas-phase soil inorganic carbon stock (excluding solid carbonates) [mol-conv m-2].
    :param CaCO3: Solid calcite stock [mol-conv m-2].
    :param MgCO3: Solid magnesite stock [mol-conv m-2].
    :param R_alk: CEC base-cation alkalinity reserve ``(f_Ca + f_Mg + f_Na + f_K) * CEC_tot`` [mol_c-conv m-2].
    :param UP_Ca: Active plant Ca uptake flux [mol-conv m-2 d-1].
    :param UP_Mg: Active plant Mg uptake flux [mol-conv m-2 d-1].
    :param UP_K: Active plant K uptake flux [mol-conv m-2 d-1].
    :param dt: Simulation timestep [d].
    :param conv_mol: Molar unit scaling factor (e.g., ``1e6`` for umol, ``1.0`` for mol) [mol-conv mol-1].
    :return: Dictionary of 1D ``float64`` arrays:

        - ``CO2_pot_Ca``, ``CO2_pot_Mg``, ``CO2_pot_K``, ``CO2_pot_Na``, ``CO2_pot``:
          potential CO2 weathering rates [g CO2 m-2 d-1].
        - ``cum_CO2_pot_Ca``, ``cum_CO2_pot_Mg``, ``cum_CO2_pot_K``, ``cum_CO2_pot_Na``,
          ``cum_CO2_pot``: cumulative potential CO2 [g CO2 m-2].
        - ``IC_stock``: total soil inorganic carbon including solid carbonates (``IC_tot + CaCO3 + MgCO3``) [g CO2 m-2].
        - ``cum_CO2_precip``: cumulative net carbonate precipitation since ``t = 0`` (CaCO3 + MgCO3) [g CO2 m-2].
        - ``cum_CO2eq_in_CEC``: cumulative net CO2-equivalent base-cation alkalinity retained on the CEC since ``t = 0`` [g CO2 m-2].
        - ``CO2_leach``: DIC leaching rate [g CO2 m-2 d-1]; ``cum_CO2_leach``: cumulative [g CO2 m-2].
        - ``CO2_uptake``: total plant base-cation uptake rate in CO2 equivalents [g CO2 m-2 d-1];
          ``cum_CO2_uptake``, ``cum_CO2_uptake_active``, ``cum_CO2_uptake_passive``:
          cumulative total, active, and passive plant uptake [g CO2 m-2].
    """
    # Normalize inputs to contiguous arrays and check ranks before entering Numba.
    EW_arr = np.ascontiguousarray(EW, dtype=np.float64)
    min_st_arr = np.ascontiguousarray(min_st, dtype=np.float64)
    if EW_arr.ndim != 2:
        raise_for_error(
            ErrorCode.CO2_INVALID_INPUT,
            f"co2_accounting: EW must be 2D (n_minerals, n_t); got shape {EW_arr.shape}",
        )
    if min_st_arr.ndim != 2:
        raise_for_error(
            ErrorCode.CO2_INVALID_INPUT,
            f"co2_accounting: min_st must be 2D (n_minerals, 6); got shape {min_st_arr.shape}",
        )

    series = {}
    for name, value in (
        ("L", L),
        ("T", T),
        ("DIC", DIC),
        ("Ca", Ca),
        ("Mg", Mg),
        ("K", K),
        ("Na", Na),
        ("IC_tot", IC_tot),
        ("CaCO3", CaCO3),
        ("MgCO3", MgCO3),
        ("R_alk", R_alk),
        ("UP_Ca", UP_Ca),
        ("UP_Mg", UP_Mg),
        ("UP_K", UP_K),
    ):
        arr = np.ascontiguousarray(value, dtype=np.float64)
        if arr.ndim != 1:
            raise_for_error(
                ErrorCode.CO2_INVALID_INPUT,
                f"co2_accounting: {name} must be 1D; got shape {arr.shape}",
            )
        series[name] = arr

    # Run compiled kernel and raise only after Numba has released its arrays.
    values, error_code, error_message = _co2_accounting(
        EW_arr,
        min_st_arr,
        series["L"],
        series["T"],
        series["DIC"],
        series["Ca"],
        series["Mg"],
        series["K"],
        series["Na"],
        series["IC_tot"],
        series["CaCO3"],
        series["MgCO3"],
        series["R_alk"],
        series["UP_Ca"],
        series["UP_Mg"],
        series["UP_K"],
        float(dt),
        float(conv_mol),
    )
    raise_for_error(error_code, error_message)
    return dict(values)


def co2_accounting_from_biogeochem(
    bg_data: Mapping[str, Any],
    L: ArrayLike,
    T: ArrayLike,
    dt: float,
    conv_mol: float,
) -> dict[str, NDArray[np.float64]]:
    """Run :func:`co2_accounting` directly on a :func:`smew.biogeochem_balance` result dict."""
    return co2_accounting(
        EW=bg_data["EW"],
        min_st=bg_data["min_st"],
        L=L,
        T=T,
        DIC=bg_data["DIC"],
        Ca=bg_data["Ca"],
        Mg=bg_data["Mg"],
        K=bg_data["K"],
        Na=bg_data["Na"],
        IC_tot=bg_data["IC_tot"],
        CaCO3=bg_data["CaCO3"],
        MgCO3=bg_data["MgCO3"],
        R_alk=bg_data["R_alk"],
        UP_Ca=bg_data["UP_Ca"],
        UP_Mg=bg_data["UP_Mg"],
        UP_K=bg_data["UP_K"],
        dt=dt,
        conv_mol=conv_mol,
    )


def co2_sequestration(
    treated: Mapping[str, NDArray[np.floating]],
    untreated: Mapping[str, NDArray[np.floating]],
) -> dict[str, NDArray[np.floating]]:
    """Compute net CO2 sequestration, efficiency and losses relative to an untreated baseline.

    Accepts dicts returned by :func:`co2_accounting` (or floating arrays with matching shapes).

    :param treated: Single-run CO2 accounting dict for the rock-amended simulation.
    :param untreated: Single-run CO2 accounting dict for the paired untreated baseline.
    :return: Dictionary of 1D floating arrays:

        - ``IC_acc``: net soil inorganic carbon accumulation [g CO2 m-2].
        - ``CO2_eff_L``: net DIC leaching rate [g CO2 m-2 d-1].
        - ``cum_CO2_eff_L``: net cumulative DIC leaching [g CO2 m-2].
        - ``cum_CO2_eff``: net cumulative CO2 sequestration (``IC_acc + cum_CO2_eff_L``) [g CO2 m-2].
        - ``CO2_efficiency``: sequestration efficiency ``cum_CO2_eff / cum_CO2_pot`` (``NaN`` where ``cum_CO2_pot <= 0``) [-].
        - ``cum_CO2_loss_uptake``, ``cum_CO2_loss_uptake_active``, ``cum_CO2_loss_uptake_passive``:
          net cumulative CO2 loss to total, active, and passive plant base-cation uptake [g CO2 m-2].
        - ``cum_CO2_loss_precip``: net cumulative CO2 loss from carbonate precipitation [g CO2 m-2].
        - ``cum_CO2_loss_CEC``: net cumulative CO2-equivalent alkalinity retained on the CEC [g CO2 m-2].
        - ``CO2_pot_*`` [g CO2 m-2 d-1] and ``cum_CO2_pot_*`` [g CO2 m-2]:
          potential CO2 series carried over from ``treated``.
    """
    IC_acc = treated["IC_stock"] - untreated["IC_stock"]  # [g CO2 m-2]
    CO2_eff_L = treated["CO2_leach"] - untreated["CO2_leach"]  # [g CO2 m-2 d-1]
    cum_CO2_eff_L = treated["cum_CO2_leach"] - untreated["cum_CO2_leach"]  # [g CO2 m-2]
    cum_CO2_eff = IC_acc + cum_CO2_eff_L  # [g CO2 m-2]

    cum_pot = treated["cum_CO2_pot"]  # [g CO2 m-2]
    CO2_efficiency = np.full_like(cum_CO2_eff, np.nan)  # [-]
    np.divide(cum_CO2_eff, cum_pot, out=CO2_efficiency, where=cum_pot > 0.0)

    cum_CO2_loss_uptake = treated["cum_CO2_uptake"] - untreated["cum_CO2_uptake"]  # [g CO2 m-2]
    cum_CO2_loss_uptake_active = treated["cum_CO2_uptake_active"] - untreated["cum_CO2_uptake_active"]  # [g CO2 m-2]
    cum_CO2_loss_uptake_passive = treated["cum_CO2_uptake_passive"] - untreated["cum_CO2_uptake_passive"]  # [g CO2 m-2]
    cum_CO2_loss_precip = treated["cum_CO2_precip"] - untreated["cum_CO2_precip"]  # [g CO2 m-2]
    cum_CO2_loss_CEC = treated["cum_CO2eq_in_CEC"] - untreated["cum_CO2eq_in_CEC"]  # [g CO2 m-2]

    result = {
        "IC_acc": IC_acc,
        "CO2_eff_L": CO2_eff_L,
        "cum_CO2_eff_L": cum_CO2_eff_L,
        "cum_CO2_eff": cum_CO2_eff,
        "CO2_efficiency": CO2_efficiency,
        "cum_CO2_loss_uptake": cum_CO2_loss_uptake,
        "cum_CO2_loss_uptake_active": cum_CO2_loss_uptake_active,
        "cum_CO2_loss_uptake_passive": cum_CO2_loss_uptake_passive,
        "cum_CO2_loss_precip": cum_CO2_loss_precip,
        "cum_CO2_loss_CEC": cum_CO2_loss_CEC,
    }
    # Carry over treated potential CO2 fields (untreated baseline has zero rock).
    for key in _POT_KEYS:
        result[key] = treated[key]
    return result
