"""Native solver interface checks independent of whole-model baselines."""

import ctypes
import logging
import os
import subprocess
import sys
import textwrap
import time

import numpy as np
import pytest
from numba import config

from smew import _utils
from smew.equations import (
    biogeochem_equations,
    biogeochem_reduced_equations,
    biogeochem_reduced_to_full,
    water_alk_equations,
)
from smew._utils import (
    BIOGEOCHEM_REDUCED_SYSTEM,
    BIOGEOCHEM_SYSTEM,
    TOTAL_TO_CEC_SYSTEM,
    WATER_ALK_SYSTEM,
    _solve_system,
)


_minpack = pytest.importorskip("smew._native._minpack")


@pytest.mark.parametrize("alkalinity", (0., 0.00101901, -0.001))
def test_native_water_alk_solver_reports_status_and_final_residual(alkalinity):
    parameters = (alkalinity, 1e-6, 1e-8, 1e-3, 1e-14)
    initial = np.array([1e-6])
    state, residual, status, evaluations = _minpack.solve(WATER_ALK_SYSTEM, initial, parameters)
    assert status == 1
    assert evaluations > 0
    np.testing.assert_array_equal(initial, [1e-6])
    np.testing.assert_allclose(residual, water_alk_equations(state, *parameters), atol=1e-16)
    assert state[0] > 0.
    np.testing.assert_allclose(residual, 0., atol=1e-14)
    scipy_state, scipy_residual = initial.copy(), np.empty(1)
    assert _solve_system(
        WATER_ALK_SYSTEM, scipy_state, np.array(parameters), scipy_residual,
        np.empty(8), 1.4901161193847656e-8,
    ) == 1
    np.testing.assert_allclose(state, scipy_state, rtol=1e-12, atol=1e-16)
    np.testing.assert_allclose(residual, scipy_residual, atol=1e-16)
    if alkalinity == 0.00101901:
        np.testing.assert_allclose(state, [1e-6], rtol=1e-12, atol=0.)


@pytest.mark.parametrize("with_al", (True, False))
def test_native_biogeochem_reduced_matches_full_system(with_al):
    from tests.test_equations import _exact_biogeochem_case

    parameters, exact_full, exact_reduced = _exact_biogeochem_case(with_al=with_al)
    reduced_initial = exact_reduced + np.array([0.5, -0.4])
    state_2d, residual_2d, status_2d, evals_2d = _minpack.solve(
        BIOGEOCHEM_REDUCED_SYSTEM, reduced_initial, parameters, xtol=1e-12,
    )
    assert status_2d == 1
    assert evals_2d > 0
    np.testing.assert_allclose(
        residual_2d, biogeochem_reduced_equations(state_2d, *parameters), atol=1e-14,
    )
    np.testing.assert_allclose(residual_2d, 0.0, atol=1e-12)

    expanded = np.array(biogeochem_reduced_to_full(state_2d, *parameters))
    np.testing.assert_allclose(expanded, exact_full, rtol=1e-10, atol=1e-15)
    np.testing.assert_allclose(
        biogeochem_equations(expanded, *parameters), 0.0, atol=1e-11,
    )

    state_16d, _, status_16d, _ = _minpack.solve(
        BIOGEOCHEM_SYSTEM, exact_full * 1.05, parameters, xtol=1e-12,
    )
    assert status_16d == 1
    np.testing.assert_allclose(expanded, state_16d, rtol=1e-9, atol=1e-14)


def test_numba_solver_entry_uses_raw_buffers_and_checks_layout():
    solver = ctypes.CDLL(_minpack.__file__).smew_solve
    solver.restype = ctypes.c_int
    solver.argtypes = (
        ctypes.c_int, ctypes.c_int, ctypes.c_void_p, ctypes.c_int,
        ctypes.c_void_p, ctypes.c_void_p, ctypes.c_double, ctypes.c_int,
        ctypes.c_void_p, ctypes.c_int,
    )
    parameters = np.array((0.0, 1e-6, 1e-8, 1e-3, 1e-14))
    state = np.array((1e-6,))
    residual = np.empty(1)
    work = np.empty(8)
    args = (parameters.ctypes.data, 5, state.ctypes.data,
            residual.ctypes.data, 1.4901161193847656e-8, 400,
            work.ctypes.data, work.size)
    assert solver(WATER_ALK_SYSTEM, 2, *args) == -2
    assert solver(WATER_ALK_SYSTEM, 1, *args) == 1
    np.testing.assert_allclose(residual, water_alk_equations(state, *parameters), atol=1e-16)


def test_workspace_is_reused_and_checked():
    workspace = _minpack.Workspace(1)
    parameters = (0.0, 1e-6, 1e-8, 1e-3, 1e-14)
    _, first, _, _ = _minpack.solve(WATER_ALK_SYSTEM, [1e-6], parameters, workspace=workspace)
    _, second, _, _ = _minpack.solve(WATER_ALK_SYSTEM, [2e-6], parameters, workspace=workspace)
    assert first is second
    with pytest.raises(ValueError, match="workspace for 13 unknowns"):
        _minpack.solve(TOTAL_TO_CEC_SYSTEM, [1.0] * 13, [1.0] * 20, workspace=workspace)
    workspace.work = np.empty(1)
    with pytest.raises(ValueError, match="workspace buffers"):
        _minpack.solve(WATER_ALK_SYSTEM, [1e-6], parameters, workspace=workspace)


def test_native_residual_failure_is_distinct_from_solver_status():
    with pytest.raises(RuntimeError, match="residual evaluation failed during solve"):
        _minpack.solve(WATER_ALK_SYSTEM, [0.0], (0.0, 1e-6, 1e-8, 1e-3, 1e-14))


@pytest.mark.parametrize(
    ("initial", "parameters", "message"),
    (
        ([1.0, 2.0], [0.0] * 5, "needs 1 state"),
        ([1.0], [0.0] * 4, "needs 5 parameters"),
    ),
)
def test_native_solver_rejects_incompatible_layouts(
    initial, parameters, message,
):
    with pytest.raises(ValueError, match=message):
        _minpack.solve(WATER_ALK_SYSTEM, initial, parameters)


def test_numba_cminpack_cache_reused_across_processes(tmp_path):
    """Compiled solver callers must hit Numba's disk cache in fresh processes."""
    script = textwrap.dedent("""
        import warnings
        import numpy as np
        import smew
        from smew.ic import _conc_to_f_CEC

        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            conc = np.array([1e-3, 5e-4, 2e-4, 2e-4, 1e-6], dtype=np.float64)
            fractions, _ = smew.conc_to_f_CEC(conc, 6.0, "loam", 1.0, 1.0)
        cache_warnings = [w for w in caught if "Cannot cache" in str(w.message)]
        assert not cache_warnings, [str(w.message) for w in cache_warnings]
        hits = sum(_conc_to_f_CEC.stats.cache_hits.values())
        misses = sum(_conc_to_f_CEC.stats.cache_misses.values())
        print(f"{hits} {misses} {fractions[0]:.12e}")
    """)
    env = {
        **os.environ,
        "NUMBA_DISABLE_JIT": "0",
        "NUMBA_CACHE_DIR": str(tmp_path),
        "SMEW_NUMBA_CACHE": "1",
    }
    first = subprocess.run(
        [sys.executable, "-c", script], env=env, capture_output=True, text=True,
    )
    assert first.returncode == 0, first.stdout + first.stderr
    hits1, misses1, val1 = first.stdout.strip().splitlines()[-1].split()
    assert (int(hits1), int(misses1)) == (0, 1)

    second = subprocess.run(
        [sys.executable, "-c", script], env=env, capture_output=True, text=True,
    )
    assert second.returncode == 0, second.stdout + second.stderr
    hits2, misses2, val2 = second.stdout.strip().splitlines()[-1].split()
    assert (int(hits2), int(misses2)) == (1, 0)
    assert float(val2) == pytest.approx(float(val1), rel=1e-14)


def test_numba_cache_package_stamp_invalidates_on_callee_edit(tmp_path):
    """Updating _source_stamp with package files invalidates callers when a callee changes."""
    (tmp_path / "callee.py").write_text(
        "from numba import njit\n@njit(cache=True)\ndef helper(x):\n    return x + 1\n",
        encoding="utf-8",
    )
    (tmp_path / "caller.py").write_text(
        textwrap.dedent("""
            from pathlib import Path
            from numba import njit
            from callee import helper

            stamp = tuple(
                (p.name, p.stat().st_mtime_ns, p.stat().st_size)
                for p in sorted(Path(__file__).parent.glob("*.py"))
            )

            @njit(cache=True)
            def entry(x):
                return helper(x) * 2

            entry._cache._cache_file._source_stamp = stamp
            value = entry(5)
            hits = sum(entry.stats.cache_hits.values())
            misses = sum(entry.stats.cache_misses.values())
            print(f"{value} {hits} {misses}")
        """),
        encoding="utf-8",
    )
    env = {**os.environ, "NUMBA_DISABLE_JIT": "0", "NUMBA_CACHE_DIR": str(tmp_path / "cache")}
    run = lambda: subprocess.run(
        [sys.executable, str(tmp_path / "caller.py")],
        cwd=tmp_path, env=env, capture_output=True, text=True,
    )
    r1 = run()
    assert r1.returncode == 0, r1.stdout + r1.stderr
    assert r1.stdout.strip().splitlines()[-1] == "12 0 1"

    r2 = run()
    assert r2.returncode == 0, r2.stdout + r2.stderr
    assert r2.stdout.strip().splitlines()[-1] == "12 1 0"

    time.sleep(0.05)
    (tmp_path / "callee.py").write_text(
        "from numba import njit\n@njit(cache=True)\ndef helper(x):\n    return x + 100\n",
        encoding="utf-8",
    )
    r3 = run()
    assert r3.returncode == 0, r3.stdout + r3.stderr
    assert r3.stdout.strip().splitlines()[-1] == "210 0 1"


@pytest.mark.skipif(config.DISABLE_JIT, reason="Requires Numba JIT enabled")
def test_smew_njit_attaches_package_stamp_and_falls_back_safely(monkeypatch, caplog):
    from smew.ic import _conc_to_f_CEC

    if _utils._CACHE_ENABLED:
        assert _conc_to_f_CEC._cache._cache_file._source_stamp == _utils._PACKAGE_STAMP
        assert len(_utils._PACKAGE_STAMP) > 0

    # Simulate a future Numba version where _cache._cache_file._source_stamp is absent.
    real_njit = _utils.njit

    def fake_njit(*args, **kwargs):
        decorator = real_njit(*args, **kwargs)
        if not kwargs.get("cache"):
            return decorator

        def wrap(fn):
            compiled = decorator(fn)
            monkeypatch.delattr(compiled._cache, "_cache_file")
            return compiled

        return wrap

    monkeypatch.setattr(_utils, "njit", fake_njit)
    monkeypatch.setattr(_utils, "_CACHE_ENABLED", True)
    monkeypatch.setattr(_utils, "_cache_fallback_warned", False)

    with caplog.at_level(logging.WARNING, logger="smew._utils"):
        @_utils._njit
        def sample_a(x):
            return x + 1.0

        @_utils._njit
        def sample_b(x):
            return x + 2.0

    assert sample_a(1.0) == 2.0
    assert sample_b(1.0) == 3.0
    assert not hasattr(sample_a, "_cache") or isinstance(sample_a._cache, type(_utils.njit(cache=False)(lambda x: x)._cache))
    warnings_logged = [r for r in caplog.records if "SMEW disabled Numba disk caching" in r.message]
    assert len(warnings_logged) == 1


@pytest.mark.skipif(config.DISABLE_JIT, reason="Requires Numba JIT enabled")
def test_smew_njit_falls_back_when_cache_dir_unwritable(monkeypatch, caplog):
    real_njit = _utils.njit

    def unwritable_njit(*args, **kwargs):
        if kwargs.get("cache"):
            def fail(_fn):
                raise RuntimeError("cannot cache function 'sample': no locator available")
            return fail
        return real_njit(*args, **kwargs)

    monkeypatch.setattr(_utils, "njit", unwritable_njit)
    monkeypatch.setattr(_utils, "_CACHE_ENABLED", True)
    monkeypatch.setattr(_utils, "_cache_fallback_warned", False)

    with caplog.at_level(logging.WARNING, logger="smew._utils"):
        @_utils._njit
        def sample(x):
            return x * 3.0

    assert sample(4.0) == 12.0
    warnings_logged = [r for r in caplog.records if "no locator available" in r.message]
    assert len(warnings_logged) == 1


def test_smew_numba_cache_env_opt_out(tmp_path):
    script = textwrap.dedent("""
        import smew
        from smew.ic import _conc_to_f_CEC
        assert sum(_conc_to_f_CEC.stats.cache_hits.values()) == 0
        assert not hasattr(_conc_to_f_CEC._cache, "_cache_file")
    """)
    env = {
        **os.environ,
        "NUMBA_DISABLE_JIT": "0",
        "NUMBA_CACHE_DIR": str(tmp_path),
        "SMEW_NUMBA_CACHE": "0",
    }
    res = subprocess.run(
        [sys.executable, "-c", script], env=env, capture_output=True, text=True,
    )
    assert res.returncode == 0, res.stdout + res.stderr
