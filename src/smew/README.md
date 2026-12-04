# SMEW

This package contains Python code implementing the Soil Model for Enhanced Weathering (SMEW) for the upper soil layers, as described by Bertagni et al. (2025).
The model simulates various biogeochemical processes within the soil, including the dynamics of different elements and species.

## Modules

- **`biogeochem`**: Contains equations related to biogeochemical processes, including ordinary differential equations (ODEs) for Ca, Mg, K, Na, Al, Si, An, Alk, IC, and MIC. Additionally, it includes an implicit system of equations for carbonate and aluminum speciation and cation adsorption.
- **`biogeochem2psd`**: Legacy two-application biogeochemical balance (deprecated).
- **`complementary`**: Has additional code for graphic or mathematical purposes.
- **`constants`**: Defines all constants used within the model.
- **`equations`**: Shared chemical-equilibrium residual equations used by both Python/SciPy and compiled Cython/cminpack solvers.
- **`errors`**: Unique model error codes and exception classes.
- **`hydroclimatic`**: Defines signals for hydroclimatic forcings such as temperature, ET0, and rain.
- **`ic`**: Specifies initial conditions for alkaline cation aqueous and adsorbed phases.
- **`moisture`**: Handles the water balance.
- **`organic_carbon`**: Manages the organic carbon balance and defines heterotrophic respiration.
- **`soil_pores`**: Estimates soil pore-size distributions for nonlinear wetting calculations.
- **`vegetation`**: Deals with vegetation dynamics and active uptake.
- **`weathering`**: Includes carbonate weathering, particle-size evolution, wetting factors, and mineral saturation indices. Note that the weathering of EW silicate minerals is in the `biogeochem` module.
- **`_native`**: Private Cython/cminpack compiled solver extensions and Numba symbol bridge.
