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
    Alk: NDArray[np.float64],
    IC_tot: NDArray[np.float64],
    CaCO3: NDArray[np.float64],
    MgCO3: NDArray[np.float64],
    UP_Ca: NDArray[np.float64],
    UP_Mg: NDArray[np.float64],
    UP_K: NDArray[np.float64],
    dt: float,
    conv_mol: float,
    frozen: NDArray[np.bool_],
) -> tuple[tuple[tuple[str, NDArray[np.float64]], ...] | None, int, str]:
    """Return (result pairs or None, error_code, error_message).

    Integrates single-run CO2 fluxes with left-endpoint Euler stepping matching
    :func:`smew.biogeochem_balance`. Array inputs must be contiguous float64
    (2D for ``EW`` and ``min_st``, 1D for time series); ``frozen`` is a 1D
    bool array or empty when unused.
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
        or Alk.shape[0] != n_t
        or IC_tot.shape[0] != n_t
        or CaCO3.shape[0] != n_t
        or MgCO3.shape[0] != n_t
        or UP_Ca.shape[0] != n_t
        or UP_Mg.shape[0] != n_t
        or UP_K.shape[0] != n_t
    ):
        return None, ErrorCode.CO2_INVALID_INPUT.value, (
            "co2_accounting: all 1D input series must match EW.shape[1] ("
            + str(n_t) + ")"
        )

    frozen_present = frozen.shape[0] > 0
    if frozen_present and frozen.shape[0] != n_t:
        return None, ErrorCode.CO2_INVALID_INPUT.value, (
            "co2_accounting: frozen length ("
            + str(frozen.shape[0]) + ") must be 0 or match n_t (" + str(n_t) + ")"
        )

    factor = MM_CO2 / conv_mol  # [g CO2 mol-conv-1]
    scale_cum = factor * dt

    # Preallocate output arrays.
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

    CO2_leach = np.empty(n_t, dtype=np.float64)
    cum_CO2_leach = np.empty(n_t, dtype=np.float64)

    CO2_uptake = np.empty(n_t, dtype=np.float64)
    cum_CO2_uptake = np.empty(n_t, dtype=np.float64)
    cum_CO2_uptake_active = np.empty(n_t, dtype=np.float64)
    cum_CO2_uptake_passive = np.empty(n_t, dtype=np.float64)

    # Previous timestep (i - 1) fluxes for integration
    prev_ca = 0.0
    prev_mg = 0.0
    prev_k = 0.0
    prev_na = 0.0
    prev_leach = 0.0
    prev_up_act = 0.0
    prev_up_pas = 0.0

    for i in range(n_t):
        # Integrate previous-step fluxes (skipped on frozen steps).
        if i == 0:
            cum_CO2_pot_Ca[0] = 0.0
            cum_CO2_pot_Mg[0] = 0.0
            cum_CO2_pot_K[0] = 0.0
            cum_CO2_pot_Na[0] = 0.0
            cum_CO2_pot[0] = 0.0
            cum_CO2_leach[0] = 0.0
            cum_CO2_uptake_active[0] = 0.0
            cum_CO2_uptake_passive[0] = 0.0
            cum_CO2_uptake[0] = 0.0
        elif frozen_present and frozen[i]:
            cum_CO2_pot_Ca[i] = cum_CO2_pot_Ca[i - 1]
            cum_CO2_pot_Mg[i] = cum_CO2_pot_Mg[i - 1]
            cum_CO2_pot_K[i] = cum_CO2_pot_K[i - 1]
            cum_CO2_pot_Na[i] = cum_CO2_pot_Na[i - 1]
            cum_CO2_pot[i] = cum_CO2_pot[i - 1]
            cum_CO2_leach[i] = cum_CO2_leach[i - 1]
            cum_CO2_uptake_active[i] = cum_CO2_uptake_active[i - 1]
            cum_CO2_uptake_passive[i] = cum_CO2_uptake_passive[i - 1]
            cum_CO2_uptake[i] = cum_CO2_uptake[i - 1]
        else:
            cum_CO2_pot_Ca[i] = cum_CO2_pot_Ca[i - 1] + scale_cum * 2.0 * prev_ca
            cum_CO2_pot_Mg[i] = cum_CO2_pot_Mg[i - 1] + scale_cum * 2.0 * prev_mg
            cum_CO2_pot_K[i] = cum_CO2_pot_K[i - 1] + scale_cum * prev_k
            cum_CO2_pot_Na[i] = cum_CO2_pot_Na[i - 1] + scale_cum * prev_na
            cum_CO2_pot[i] = cum_CO2_pot_Ca[i] + cum_CO2_pot_Mg[i] + cum_CO2_pot_K[i] + cum_CO2_pot_Na[i]
            cum_CO2_leach[i] = cum_CO2_leach[i - 1] + scale_cum * prev_leach
            cum_CO2_uptake_active[i] = cum_CO2_uptake_active[i - 1] + scale_cum * prev_up_act
            cum_CO2_uptake_passive[i] = cum_CO2_uptake_passive[i - 1] + scale_cum * prev_up_pas
            cum_CO2_uptake[i] = cum_CO2_uptake_active[i] + cum_CO2_uptake_passive[i]

        # Weathering cation release fluxes [mol-conv m-2 d-1].
        ca_rel = 0.0
        mg_rel = 0.0
        k_rel = 0.0
        na_rel = 0.0
        for m in range(n_min):
            ew_mi = EW[m, i]
            ca_rel += min_st[m, 0] * ew_mi
            mg_rel += min_st[m, 1] * ew_mi
            k_rel += min_st[m, 2] * ew_mi
            na_rel += min_st[m, 3] * ew_mi

        # Leaching and active/passive plant alkalinity uptake fluxes [mol-conv m-2 d-1].
        leach_flux = L[i] * DIC[i] * 1000.0
        up_act_flux = 2.0 * (UP_Ca[i] + UP_Mg[i]) + UP_K[i]
        up_pas_flux = T[i] * 1000.0 * Alk[i]

        # Convert rates [g CO2 m-2 d-1] and stocks [g CO2 m-2].
        pot_ca = factor * 2.0 * ca_rel
        pot_mg = factor * 2.0 * mg_rel
        pot_k = factor * k_rel
        pot_na = factor * na_rel
        CO2_pot_Ca[i] = pot_ca
        CO2_pot_Mg[i] = pot_mg
        CO2_pot_K[i] = pot_k
        CO2_pot_Na[i] = pot_na
        CO2_pot[i] = pot_ca + pot_mg + pot_k + pot_na

        carb = CaCO3[i] + MgCO3[i]
        IC_stock[i] = factor * (IC_tot[i] + carb)
        cum_CO2_precip[i] = factor * carb
        CO2_leach[i] = factor * leach_flux
        CO2_uptake[i] = factor * (up_act_flux + up_pas_flux)

        prev_ca = ca_rel
        prev_mg = mg_rel
        prev_k = k_rel
        prev_na = na_rel
        prev_leach = leach_flux
        prev_up_act = up_act_flux
        prev_up_pas = up_pas_flux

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
    Alk: ArrayLike,
    IC_tot: ArrayLike,
    CaCO3: ArrayLike,
    MgCO3: ArrayLike,
    UP_Ca: ArrayLike,
    UP_Mg: ArrayLike,
    UP_K: ArrayLike,
    dt: float,
    conv_mol: float,
    frozen: ArrayLike | None = None,
) -> dict[str, NDArray[np.float64]]:
    """Compute gross single-run CO2 rates [g m-2 d-1], stocks and cumulatives [g m-2].

    All inputs use native :func:`smew.biogeochem_balance` and
    :func:`smew.moisture_balance` units, parameterized by ``conv_mol``.
    Numba callers should use :func:`co2_accounting_numba`.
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
        ("Alk", Alk),
        ("IC_tot", IC_tot),
        ("CaCO3", CaCO3),
        ("MgCO3", MgCO3),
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

    if frozen is None:
        frozen_arr = np.empty(0, dtype=np.bool_)
    else:
        frozen_arr = np.ascontiguousarray(frozen, dtype=np.bool_)
        if frozen_arr.ndim != 1:
            raise_for_error(
                ErrorCode.CO2_INVALID_INPUT,
                f"co2_accounting: frozen must be 1D; got shape {frozen_arr.shape}",
            )

    # Run compiled kernel and raise only after Numba has released its arrays.
    values, error_code, error_message = _co2_accounting(
        EW_arr,
        min_st_arr,
        series["L"],
        series["T"],
        series["DIC"],
        series["Alk"],
        series["IC_tot"],
        series["CaCO3"],
        series["MgCO3"],
        series["UP_Ca"],
        series["UP_Mg"],
        series["UP_K"],
        float(dt),
        float(conv_mol),
        frozen_arr,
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
        Alk=bg_data["Alk"],
        IC_tot=bg_data["IC_tot"],
        CaCO3=bg_data["CaCO3"],
        MgCO3=bg_data["MgCO3"],
        UP_Ca=bg_data["UP_Ca"],
        UP_Mg=bg_data["UP_Mg"],
        UP_K=bg_data["UP_K"],
        dt=dt,
        conv_mol=conv_mol,
        frozen=bg_data.get("frozen"),
    )


def co2_sequestration(
    treated: Mapping[str, NDArray[np.floating]],
    untreated: Mapping[str, NDArray[np.floating]],
) -> dict[str, NDArray[np.floating]]:
    """Compute net CO2 sequestration, efficiency and losses relative to an untreated baseline.

    Accepts dicts returned by :func:`co2_accounting` (or floating arrays with matching shapes).
    """
    IC_acc = treated["IC_stock"] - untreated["IC_stock"]
    CO2_eff_L = treated["CO2_leach"] - untreated["CO2_leach"]
    cum_CO2_eff_L = treated["cum_CO2_leach"] - untreated["cum_CO2_leach"]
    cum_CO2_eff = IC_acc + cum_CO2_eff_L

    cum_pot = treated["cum_CO2_pot"]
    CO2_efficiency = np.full_like(cum_CO2_eff, np.nan)
    np.divide(cum_CO2_eff, cum_pot, out=CO2_efficiency, where=cum_pot > 0.0)

    result = {
        "IC_acc": IC_acc,
        "CO2_eff_L": CO2_eff_L,
        "cum_CO2_eff_L": cum_CO2_eff_L,
        "cum_CO2_eff": cum_CO2_eff,
        "CO2_efficiency": CO2_efficiency,
        "cum_CO2_loss_uptake": treated["cum_CO2_uptake"] - untreated["cum_CO2_uptake"],
        "cum_CO2_loss_uptake_active": (treated["cum_CO2_uptake_active"] - untreated["cum_CO2_uptake_active"]),
        "cum_CO2_loss_uptake_passive": (treated["cum_CO2_uptake_passive"] - untreated["cum_CO2_uptake_passive"]),
        "cum_CO2_loss_precip": treated["cum_CO2_precip"] - untreated["cum_CO2_precip"],
    }
    # Carry over treated potential CO2 fields (untreated baseline has zero rock).
    for key in _POT_KEYS:
        result[key] = treated[key]
    return result
