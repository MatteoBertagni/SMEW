# Native declarations for the arithmetic maintained in equations.py.
# Scalar arguments are double precision; vector state/output use C pointers.
# The solver validates vector lengths before entering these functions.
# Edit calculations in equations.py; update types here for new local variables.
# Keep function arguments in the same order as equations.py and its callers.

import cython
from libc.math cimport exp


cdef double water_alk_residual(
    double H,
    double Alk,
    double k1,
    double k2,
    double CO2_w,
    double k_w,
) noexcept nogil


# Declare local variables as C doubles for native compilation; declaration order does not matter.
@cython.locals(
    Alk=cython.double,
    CO2_w=cython.double,
    H=cython.double,
    R_alk=cython.double,
    Al_w=cython.double,
    Al=cython.double, Mg=cython.double, Ca=cython.double, Na=cython.double, K=cython.double,
    f_Al=cython.double, f_Mg=cython.double, f_Na=cython.double, f_K=cython.double,
    f_H=cython.double, f_Ca=cython.double,
    nZrs1000=cython.double,
)
cdef int biogeochem_residual(
    const double *p,
    double Alk_tot, double n, double Zr, double s,
    double IC_tot, double k1, double k2, double k_H, double k_w,
    double CEC_tot, double conv_Al, double Al_tot,
    double K1, double K2, double K3, double K4,
    double Mg_tot, double Ca_tot, double Na_tot, double K_tot,
    double K_Ca_Al, double K_Ca_Mg, double K_Ca_Na,
    double K_Ca_K, double K_Ca_H,
    double *out,
) noexcept nogil


@cython.locals(
    H=cython.double, r=cython.double, r2=cython.double, r3=cython.double,
    nZr1000=cython.double, nZrs1000=cython.double,
    H2=cython.double,
    CO2_w=cython.double, Alk=cython.double,
    Ca=cython.double, f_Ca=cython.double,
    Mg=cython.double, f_Mg=cython.double,
    inv_sqrt_Na=cython.double, Na=cython.double, f_Na=cython.double,
    inv_sqrt_K=cython.double, K=cython.double, f_K=cython.double,
    alpha_Al=cython.double, inv_sqrt_Al=cython.double,
    Al_w=cython.double, Al=cython.double, f_Al=cython.double,
    f_H=cython.double, R_alk=cython.double,
)
cdef (
    double, double, double, double, double, double, double, double,
    double, double, double, double, double, double, double, double,
) biogeochem_reduced_to_full(
    const double *p,
    double Alk_tot, double n, double Zr, double s,
    double IC_tot, double k1, double k2, double k_H, double k_w,
    double CEC_tot, double conv_Al, double Al_tot,
    double K1, double K2, double K3, double K4,
    double Mg_tot, double Ca_tot, double Na_tot, double K_tot,
    double K_Ca_Al, double K_Ca_Mg, double K_Ca_Na,
    double K_Ca_K, double K_Ca_H,
) noexcept nogil


@cython.locals(
    Alk=cython.double, CO2_w=cython.double, H=cython.double, R_alk=cython.double,
    Al_w=cython.double, Al=cython.double, Mg=cython.double, Ca=cython.double,
    Na=cython.double, K=cython.double, f_Al=cython.double, f_Mg=cython.double,
    f_Na=cython.double, f_K=cython.double, f_H=cython.double, f_Ca=cython.double,
    nZrs1000=cython.double, abs_alk=cython.double, scale_alk=cython.double,
)
cdef int biogeochem_reduced_residual(
    const double *p,
    double Alk_tot, double n, double Zr, double s,
    double IC_tot, double k1, double k2, double k_H, double k_w,
    double CEC_tot, double conv_Al, double Al_tot,
    double K1, double K2, double K3, double K4,
    double Mg_tot, double Ca_tot, double Na_tot, double K_tot,
    double K_Ca_Al, double K_Ca_Mg, double K_Ca_Na,
    double K_Ca_K, double K_Ca_H,
    double *out,
) noexcept nogil



cdef double cec_calcium_residual(
    double f_Ca,
    double Al,
    double conv_Al,
    double Ca,
    double Mg,
    double Na,
    double K,
    double H,
    double K_Ca_Al,
    double K_Ca_Mg,
    double K_Ca_Na,
    double K_Ca_K,
    double K_Ca_H,
) noexcept nogil



cdef double f_cec_alk_to_conc_residual(
    double Ca,
    double f_Ca,
    double K_Ca_Mg,
    double f_Mg,
    double K_Ca_Na,
    double f_Na,
    double K_Ca_K,
    double f_K,
    double Alk_in,
) noexcept nogil



# Declare local variables as C doubles for native compilation; declaration order does not matter.
@cython.locals(
    Al_w=cython.double, Al=cython.double, Al_tot=cython.double,
    Mg=cython.double, Ca=cython.double, Na=cython.double, K=cython.double,
    f_Mg=cython.double, f_Na=cython.double, f_K=cython.double, f_Ca=cython.double,
    f_Al=cython.double, f_H=cython.double,
)
cdef int total_to_cec_residual(
    const double *p,
    double H, double n, double Zr, double s,
    double CEC_tot, double conv_Al,
    double K1, double K2, double K3, double K4,
    double Ca_tot, double Mg_tot, double K_tot, double Na_tot,
    double f_acid,
    double K_Ca_Al, double K_Ca_Mg, double K_Ca_Na,
    double K_Ca_K, double K_Ca_H, double *out,
) noexcept nogil
