# SPDX-License-Identifier: AGPL-3.0-only
"""Cache-safe cminpack symbol bridge for Numba-compiled solver calls."""

import ctypes

import llvmlite.binding as llvm
from llvmlite import ir
import numpy as np
from numba import types
from numba.extending import intrinsic

from smew._native import _minpack

_SOLVE_SYMBOL = "smew_solve"

# Keep the shared library handle alive for the lifetime of the process so the
# registered symbol address remains valid across cached Numba invocations.
_library = ctypes.CDLL(_minpack.__file__)
_solve_address = ctypes.cast(_library.smew_solve, ctypes.c_void_p).value
if not _solve_address:
    raise ValueError("Could not resolve native symbol 'smew_solve'")

# Register the C entry point by name with LLVM's dynamic linker so compiled
# Numba artifacts emit a symbolic call instead of baking an ASLR-dependent
# function pointer, enabling on-disk Numba caching across processes.
llvm.add_symbol(_SOLVE_SYMBOL, _solve_address)


@intrinsic
def _call_smew_solve(
    typingctx,
    system,
    n,
    parameters_ptr,
    parameter_count,
    state_ptr,
    residual_ptr,
    xtol,
    maxfev,
    work_ptr,
    work_len,
):
    """Lower a direct nogil call to the external C symbol ``smew_solve``.

    Using an @intrinsic lets LLVM emit a named external call resolved at load
    time via ``llvm.add_symbol`` (cache-safe across ASLR), whereas calling a
    ctypes function pointer bakes the runtime address into the IR.
    """
    # Must stay strictly in sync with `cdef public int smew_solve(...)` in _minpack.pyx.
    sig = types.intc(
        types.intc,     # Equation system: water, hydrogen, biogeochemistry…
        types.intc,     # Number of unknowns
        types.voidptr,  # Address of the parameter array
        types.intc,     # Number of parameters
        types.voidptr,  # Address of the state array: guess in, solution out
        types.voidptr,  # Address of the residual array
        types.float64,  # Convergence tolerance: xtol
        types.intc,     # Maximum number of equation evaluations
        types.voidptr,  # Address of the solver's working array
        types.intc,     # Length of the working array
    )

    def codegen(context, builder, signature, args):
        # Query Numba's target-specific LLVM types for C int, double, and void*.
        c_int = context.get_value_type(types.intc)
        c_double = context.get_value_type(types.float64)
        c_voidptr = context.get_value_type(types.voidptr)
        fnty = ir.FunctionType(
            c_int,
            (
                c_int, c_int, c_voidptr, c_int, c_voidptr, c_voidptr,
                c_double, c_int, c_voidptr, c_int,
            ),
        )
        # Reuse the external declaration if this LLVM module already calls smew_solve.
        fn = builder.module.globals.get(_SOLVE_SYMBOL)
        if fn is None:
            fn = ir.Function(builder.module, fnty, name=_SOLVE_SYMBOL)
        return builder.call(fn, args)

    return sig, codegen


def _solve_with_cminpack(system, state, parameters, residual, work, xtol):
    """Return the native status, including failures, without raising in Numba.

    Exceptions escaping an allocating Numba caller leak its live arrays. The
    Python entry points raise after the compiled calculation has returned.
    """
    # Cast scalars to C int / double and pass contiguous array data pointers
    # (`.ctypes.data`) directly to Cython/cminpack without acquiring the GIL.
    return _call_smew_solve(
        np.intc(system),
        np.intc(state.size),
        parameters.ctypes.data,
        np.intc(parameters.size),
        state.ctypes.data,
        residual.ctypes.data,
        np.float64(xtol),
        np.intc(200 * (state.size + 1)),
        work.ctypes.data,
        np.intc(work.size),
    )
