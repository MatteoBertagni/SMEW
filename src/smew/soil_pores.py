# SPDX-License-Identifier: AGPL-3.0-only
# -*- coding: utf-8 -*-

import numpy as np
from smew._utils import _njit
from .constants import soil_hydraulic_const

#------------------------------------------------------------------------------

# Constants for the double exponential (DE) model of soil pores
# Ding et al. (2016) http://dx.doi.org/10.1016/j.still.2015.10.007 

ding2016_param = {
    "clay": dict(C=0.288, A1=0.121, h1=5447.5, A2=0.079, h2=269.0),
    "silty clay": dict(C=0.192, A1=0.140, h1=4031.7, A2=0.201, h2=269.9),
    "silty clay loam": dict(C=0.258, A1=0.092, h1=7883.8, A2=0.081, h2=761.6),
    "clay loam": dict(C=0.224, A1=0.154, h1=2679.4, A2=0.209, h2=55.7),
    "sandy clay loam": dict(C=0.205, A1=0.143, h1=24893.3, A2=0.116, h2=248.5),
    "silt loam": dict(C=0.130, A1=0.155, h1=9683.5, A2=0.122, h2=293.2),
    "loam": dict(C=0.170, A1=0.174, h1=5621.3, A2=0.164, h2=145.5),
    "silt": dict(C=0.099, A1=0.156, h1=919.3, A2=0.156, h2=919.0),
    "sandy loam": dict(C=0.089, A1=0.143, h1=5445.5, A2=0.190, h2=240.1),
    "sand": dict(C=0.047, A1=0.050, h1=960.2, A2=0.346, h2=32.4),
}

# Immutable lookup values are usable directly from Numba.
_DING2016_PARAMETERS = tuple(
    (soil, (p["C"], p["A1"], p["h1"], p["A2"], p["h2"]))
    for soil, p in ding2016_param.items()
)

MPA_TO_CM_H2O = 10197.16213

# Relative width of the end segments in _saturation_pore_pdf
_END_WIDTH = 1e-6

#------------------------------------------------------------------------------

@_njit
def _ding2016_parameters(soil):
    if soil == "loamy sand":
        soil = "sand"
    elif soil == "sandy clay":
        soil = "sandy clay loam"
    for name, parameters in _DING2016_PARAMETERS:
        if name == soil:
            return parameters
    raise ValueError("Invalid soil type!")


@_njit
def _saturation_pore_pdf(pore_d, S, dS):
    """
    Pore density whose CDF is the saturation S(d) = theta(d)/n, with dS = dS/dd.
    Saturation below S[0] and above S[-1] goes in narrow segments at the two ends.
    """
    if S[0] >= 1.0:
        raise ValueError("The retention curve holds more water than the porosity at h_max.")

    # Truncate at saturation
    k = pore_d.size
    for i in range(1, pore_d.size):
        if S[i] >= 1.0:
            k = i
            break
    if k < pore_d.size:
        d_sat = pore_d[k - 1] + (1.0 - S[k - 1]) * (pore_d[k] - pore_d[k - 1]) / (S[k] - S[k - 1])
        d_main = np.append(pore_d[:k], d_sat)
        S_main = np.append(S[:k], 1.0)
        pdf_main = np.append(dS[:k], np.interp(d_sat, pore_d, dS))
    else:
        d_main, S_main, pdf_main = pore_d, S, dS

    # Rescale to the saturation range of the curve
    pdf_main = pdf_main * (S_main[-1] - S_main[0]) / np.trapezoid(pdf_main, d_main)

    # Water below the smallest pore
    width = _END_WIDTH * d_main[0]
    pore_d_out = np.append(d_main[0] - width, d_main)
    pdf_out = np.append(2.0 * S_main[0] / width - pdf_main[0], pdf_main)

    # Porosity above the largest pore
    gap = 1.0 - S_main[-1]
    if gap > 0.0:
        width = _END_WIDTH * d_main[-1]
        pore_d_out = np.append(pore_d_out, d_main[-1] + width)
        pdf_out = np.append(pdf_out, 2.0 * gap / width - pdf_main[-1])

    pdf_out = np.maximum(pdf_out, 0.0)
    return pore_d_out, pdf_out / np.trapezoid(pdf_out, pore_d_out)


@_njit
def pore_pdf_ding2016(soil, n_points=500, h_min=10.0, h_max=10*MPA_TO_CM_H2O):

    """
    Pore-size distribution from the Ding et al. (2016) double-exponential retention curve.
    Pore diameter is d = 2 * 0.149 / h, with suction h [cm H2O] between h_min and h_max.

    Returns
    -------
    pore_d : ndarray
        Pore diameter [m].
    pore_pdf : ndarray
        Pore density per unit diameter [1/m].
    """

    C, A1, h1, A2, h2 = _ding2016_parameters(soil)
    n = soil_hydraulic_const(soil)[3]

    h = np.logspace(np.log10(h_max), np.log10(h_min), n_points)

    theta = C + A1 * np.exp(-h / h1) + A2 * np.exp(-h / h2)

    pore_d = 2.0 * (0.149 / h) * 1e-2

    # dtheta/dd
    dtheta = (A1 * np.exp(-h / h1) / h1 + A2 * np.exp(-h / h2) / h2) * h / pore_d

    return _saturation_pore_pdf(pore_d, theta / n, dtheta / n)
 
#------------------------------------------------------------------------------

@_njit
def pore_pdf_campbell(soil, n_points=500, h_max=10*MPA_TO_CM_H2O):
    
    """
    Pore-size distribution from the Campbell retention curve used in SMEW, s = (d/d_max)^(1/b).
    Pore diameter is d = 2 * 0.149 / h, with suction h [cm H2O] up to h_max.

    Returns
    -------
    pore_d : ndarray
        Pore diameter [m].
    pore_pdf : ndarray
        Pore density per unit diameter [1/m].
    """

    psi_s_log_cm, b, K_s, n = soil_hydraulic_const(soil)

    pore_d_max = 2.0 * (0.149 / psi_s_log_cm) * 1e-2
    pore_d_min = 2.0 * (0.149 / h_max) * 1e-2

    pore_d = np.logspace(np.log10(pore_d_min), np.log10(pore_d_max), n_points)

    S = (pore_d / pore_d_max) ** (1.0 / b)
    S[-1] = 1.0

    return _saturation_pore_pdf(pore_d, S, S / (b * pore_d))

#------------------------------------------------------------------------------

@_njit
def soil_pore_pdf(soil, pore_model="campbell", n_points=500, h_min=10.0, h_max=10*MPA_TO_CM_H2O):
        
    """
    Estimate pore diameter PDF from soil texture.

    pore_model='campbell' (default) uses the SMEW Campbell retention curve.
    pore_model='ding2016' uses Ding et al. (2016) DE parameters.

    h_min (ding2016 only) and h_max are the suction limits [cm H2O].
    Default h_max is 10 MPa, SMEW's hygroscopic point.
    """

    if pore_model == "ding2016":
        return pore_pdf_ding2016(
            soil,
            n_points=n_points,
            h_min=h_min,
            h_max=h_max,
        )

    if pore_model == "campbell":
        return pore_pdf_campbell(
            soil,
            n_points=n_points,
            h_max=h_max,
        )

    raise ValueError("pore_model must be 'ding2016' or 'campbell'.")
