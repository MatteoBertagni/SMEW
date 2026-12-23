# Changelog

## 1.6.0

### Added

- `biogeochem_balance(..., use_reduced_solver=True)`: the soil chemistry at each
  timestep is now solved as a 2-unknown system in `[ln(H), ln(sqrt(f_Ca/Ca))]`,
  with the other 14 species obtained in closed form. It is algebraically
  equivalent to the previous 16-unknown system, keeps every concentration
  positive, and is several times faster. Pass `use_reduced_solver=False` to use
  the 16-unknown solve; both are checked against the same regression references.
- Native-resolution CO2 sequestration accounting in `smew.co2`
  (`co2_accounting`, `co2_accounting_numba`, `co2_accounting_from_biogeochem`,
  and `co2_sequestration`).

### Changed

- Zero initial dissolved concentrations (`conc_in`) no longer fail with a
  non-finite chemistry residual under the default reduced solver.
- `soil_pore_pdf` uses `'campbell'` by default (was `'ding2016'`), as in the SMEW hydrology.
- Pore PDFs use the exact derivative of the retention curve.
- `biogeochem_balance` computes the pore CDF only once.
- New `rock_rough_const` in `constants.py` for the rock roughness constants a and b.

### Fixed

- Pore PDFs are now per unit diameter (dF/dd), not per log-diameter. The nonlinear wet surface
  fraction, and weathering, are much lower.
- The pore CDF now equals the SMEW saturation θ/n.
- The nonlinear wet surface fraction uses the rock area with roughness, as in `SA`, and works
  with a single size class or fully dissolved rock.
- `biogeochem_balance` keeps `lmax` fixed at the maximum particle diameter at application.

## 1.5.0

### Added

- Persistent on-disk Numba caching for compiled SMEW functions, including
  `cminpack` solver callers via a cache-safe LLVM symbol bridge (`smew_solve`),
  greatly reducing cold-start time across Python sessions.
- Automatic package-wide cache invalidation when any SMEW Python source file
  changes, safe fallback to uncached JIT on read-only environments or
  unsupported Numba cache layouts, and `SMEW_NUMBA_CACHE=0` to disable disk
  caching.

### Changed

- `spin clean` and `spin clean-build` now also remove Numba cache files
  (`*.nbc`, `*.nbi`) under `src/smew/`.

## 1.4.0

### Added

- `smew.ic.f_CEC_Alk_to_conc` to recalculate dissolved cation concentrations
  and the calcium/hydrogen exchange coefficient, with Python and compiled solvers.
- More detailed solver error diagnostics.

### Changed

- `soil_const` has a new argument `fc_conductivity_ratio` (default `0.02`) and now
  returns the saturation at field capacity. The returned tuple is extended to include
  it as `s_fc`: `(s_h, s_w, s_i, s_fc, b, K_s, n)`.
- Numba callers must use `veg_seasonal_numba`, returning `(result, code, message)`;
  `veg_seasonal` raises exceptions for invalid parameters or failed growth calculations.
- Move the package to `src/smew`; update builds and documentation accordingly.
- Replaced Make commands with Spin for consistent development commands on Windows, 
  macOS, and Linux.

### Fixed

- Log an error and fall back to Python/SciPy chemistry solves when the native extensions
  are missing or cannot load.
- Automatically adjust initial chemistry when cation charge is insufficient
  for the prescribed alkalinity.
- Handle zero vegetation capacity, invalid growth inputs, biomass overshoot,
  and harvest alignment for partial seasons.
- Restore notebook illustrations and correct documentation logo paths.

## 1.3.0

Changes since 1.2.0.

### Added

- **Nonlinear weathering:** rock surface contact with water can now depend on
  soil pore sizes, rock particle sizes, and the pore/particle mixing. Pore 
  distributions can be estimated from soil texture using Ding or Campbell models. 
  Constant and linear wetting remain available; linear is the default.
- **Freezing approximation:** when soil temperature is supplied to the dynamic
  water balance, temperatures at or below 0 °C hold soil moisture constant,
  suppress water fluxes, and store precipitation as snow/ice; above 0 °C,
  temperature-dependent melting supplies water. Independently, respiration is
  zero at or below 0 °C, and the main biogeochemistry model holds aqueous
  chemistry fixed and stops weathering and nutrient uptake, while gas-phase
  CO₂ diffusion continues. Vegetation growth has no freezing cutoff.
- **Seasonal vegetation:** add `veg_seasonal` for logistic growth over prescribed
  crop seasons, returning separate vegetation biomass and harvested biomass
  time series.

### Changed

- **Soil and carbon balance:** updated flexible soil moisture thresholds based on 
  water potential values using the Campbell water retention relation. 
  Respiration now uses the average of temperatures above
  0 °C as its reference. Steady-state carbon estimates now combine moisture and
  temperature effects at each timestep before averaging.
- **Numerical architecture:** shared equations in `smew.equations` support Python
  and compiled execution. Numba compiles the main numerical routines; Cython and
  bundled CMINPACK handle compiled nonlinear solves with reusable work arrays.
  Set `NUMBA_DISABLE_JIT=1` before import to use Python/SciPy.
- **Errors and interfaces:** numerical failures expose `SMEWError` exceptions with
  unique codes and diagnostic context. Public `*_numba` entry points return
  results, codes, and messages, allowing failed simulations to release arrays
  before Python raises an exception.
- **Packaging and verification:** require Python 3.11+ and NumPy 2+; add Numba as
  a dependency, compiled wheels for Linux/macOS/Windows, and a shared version
  definition. Add a marimo example and automated regression, physical-range,
  Python/compiled agreement, memory-release, and package checks.

### Removed

 - Removed Kelland equations and code.

### Fixed

- Account for excess water at the numerical saturation cap; correct soil-class
  handling and vegetation boundary indexing.

### Deprecated

- `biogeochem_balance2psd` now emits a deprecation warning and is scheduled for
  removal in a future release.
