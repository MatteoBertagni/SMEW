"""Pore-size distribution and nonlinear wet surface fraction (Anand et al., 2026)."""

import numpy as np
import pytest

import smew
from smew.constants import soil_hydraulic_const
from smew.soil_pores import ding2016_param


def saturation(soil, model, d):
    psi_s, b, _, n = soil_hydraulic_const(soil)
    h = 2 * 0.149e-2 / d
    if model == "campbell":
        return np.minimum((psi_s / h)**(1 / b), 1.)
    p = ding2016_param[soil]
    theta = p["C"] + p["A1"] * np.exp(-h / p["h1"]) + p["A2"] * np.exp(-h / p["h2"])
    return np.minimum(theta / n, 1.)


@pytest.mark.parametrize("soil", sorted(ding2016_param))
@pytest.mark.parametrize("model", ("campbell", "ding2016"))
def test_pore_cdf_is_soil_saturation(soil, model):
    d, cdf = smew.normalized_cumulative_area(*smew.soil_pore_pdf(soil, model))
    np.testing.assert_allclose(cdf[1:-1], saturation(soil, model, d[1:-1]), atol=5e-3)


def test_wet_fraction_of_simple_cases():
    pores = np.array([0., 200e-6]), np.ones(2)  # largest wet pore: s*200 um
    d = np.array([50e-6, 150e-6])
    number = np.array([3., 1.]) / (d**(2 + smew.rock_rough_const()[1]) * np.array([50e-6, 100e-6]))  # areas 3:1
    assert smew.wet_f_Anand(*pores, 0.25, d, number) == pytest.approx(0.75)
    assert smew.wet_f_Anand(*pores, 0.5, d, number) == pytest.approx(0.875)
    assert smew.wet_f_Anand(*pores, 0.5, d, number, 0.5) == pytest.approx(0.75)  # imperfect mixing
    assert smew.wet_f_Anand(*pores, 0.25, np.array([100e-6]), np.ones(1)) == pytest.approx(0.5)  # single class
    assert smew.wet_f_Anand(*pores, 0.5, d, np.zeros(2)) == 0.  # no rock left


@pytest.mark.parametrize("mixalf", (1., 0.9))
def test_model_matches_public_function(mixalf):
    s = np.array([0.5, 0.7, 0.8, 0.9, 0.95, 0.98])
    x = np.ones(s.size)
    pore_d, pore_pdf = smew.soil_pore_pdf("loam")
    fractions = np.array((.6, .2, .08, .05, .04, .03))
    conc, constants = smew.f_CEC_to_conc(fractions, 6., "loam", 1., 1.)
    result = smew.biogeochem_balance(
        n=.4, s=s, L=x*0, T=x*0, I=x*0, v=x*0, k_v=1., RAI=1., root_d=.001, Zr=.3,
        r_het=x*.001, r_aut=x*.001, D=x*.01, temp_soil=x*20., pH_in=6.,
        conc_in=conc, f_CEC_in=fractions, K_CEC=constants, CEC_tot=.1, Si_in=.001,
        CaCO3_in=0., MgCO3_in=0., M_rock_in=100., t_app=0., mineral=("forsterite",),
        rock_f_in=np.array([1.]), d_in=np.array([2e-6, 20e-6, 60e-6, 150e-6, 400e-6]),
        psd_perc_in=np.array([.1, .2, .3, .2, .2]), SSA_in=np.nan, diss_f=1., dt=1/24.,
        conv_Al=1., conv_mol=1., keyword_add=0, keyword_ssa="nonlinear",
        pore_d_in=pore_d, pore_pdf_in=pore_pdf, rho_rock_in=3e6, mixalf_in=mixalf,
    )
    d, number = result["d"], result["psd_rock_num"]
    expected = [smew.wet_f_Anand(pore_d, pore_pdf, s[i], d[:, i], number[:, i], mixalf, d[-1, 0]) for i in range(s.size)]
    np.testing.assert_allclose(result["wet_f"], expected, rtol=1e-9)
    assert result["wet_f"][-1] > 0 and d[0, -1] < d[0, 0]
