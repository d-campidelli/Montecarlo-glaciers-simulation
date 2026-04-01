# Montecarlo-glaciers-simulation

A **Monte Carlo simulation written in C++17** that models glacier mass loss and
sea-level rise under different climate scenarios.  The tool samples uncertain
physical parameters from probability distributions and integrates a
temperature-index (degree-day) glacier mass-balance model year-by-year from
2000 to 2100, producing ensemble percentile statistics for each IPCC emissions
pathway.

---

## Features

| Feature | Details |
|---|---|
| **Physics model** | Temperature-index (degree-day) mass balance + Bahr area–volume scaling |
| **Climate scenarios** | RCP 2.6, RCP 4.5, RCP 8.5 (IPCC AR6 temperature anomalies) |
| **Monte Carlo engine** | Per-run Gaussian perturbation of melt factor, initial volume, accumulation fraction, and temperature noise |
| **Reproducibility** | Seeded Mersenne-Twister PRNG (`--seed`) |
| **Interpolation** | Piecewise-linear and natural cubic spline (`interp::CubicSpline`) |
| **Statistics** | Percentiles (p05/p25/p50/p75/p95), mean, std, bootstrap CI |
| **Input data** | 20 reference glaciers from the Randolph Glacier Inventory (RGI 6.0); IPCC AR6 projections; Church & White (2011) + satellite altimetry historical sea-level record |
| **Output** | Per-scenario CSV files with annual ensemble statistics |

---

## Repository layout

```
.
├── CMakeLists.txt               # CMake build system
├── include/
│   ├── climate.h                # Climate scenario (RCP) model
│   ├── glacier.h                # Glacier data structures & physics
│   ├── interpolation.h          # Linear & cubic-spline interpolation
│   ├── simulation.h             # Monte Carlo engine interface
│   └── statistics.h             # Descriptive statistics & bootstrap CI
├── src/
│   ├── main.cpp                 # CLI entry point
│   ├── climate.cpp
│   ├── glacier.cpp
│   ├── interpolation.cpp
│   ├── simulation.cpp
│   └── statistics.cpp
├── data/
│   ├── glacier_inventory.csv    # 20 reference glaciers (RGI-based)
│   ├── climate_projections.csv  # IPCC AR6 temperature anomaly projections
│   └── historical_sea_level.csv # Observed global mean sea level (1880–2022)
└── tests/
    └── test_simulation.cpp      # 66 unit & integration tests
```

---

## Building

**Requirements:** CMake ≥ 3.14 and a C++17 compiler (GCC ≥ 7 / Clang ≥ 5 /
MSVC 2017).

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
```

The build copies `data/` next to the executables so that the default relative
paths work without additional configuration.

---

## Running

```bash
# Run all three scenarios with 10 000 replicates (default settings)
./build/glacier_sim

# Faster test run – 1 000 replicates, RCP 8.5 only, custom output directory
./build/glacier_sim --runs 1000 --scenario rcp85 --output-dir results/

# Full option reference
./build/glacier_sim --help
```

### CLI options

| Flag | Default | Description |
|---|---|---|
| `--glacier-data <path>` | `data/glacier_inventory.csv` | Glacier inventory CSV |
| `--climate-data <path>` | `data/climate_projections.csv` | IPCC projection CSV |
| `--output-dir <path>` | `results` | Directory for output CSVs |
| `--runs <n>` | `10000` | Number of Monte Carlo replicates |
| `--seed <n>` | `42` | PRNG seed (0 = non-deterministic) |
| `--start-year <year>` | `2000` | First simulation year |
| `--end-year <year>` | `2100` | Last simulation year |
| `--scenario <name>` | `all` | `rcp26` / `rcp45` / `rcp85` / `all` |

### Output files

Each scenario produces a CSV in the output directory:

```
<SCENARIO>_total_slr_mm.csv
```

Columns: `year, p05, p25, p50, mean, p75, p95, std` (all values in millimetres
of cumulative sea-level rise from the 20 reference glaciers).

### Example console output

```
================================================================
  Monte Carlo Glacier Melt / Sea-Level Rise Simulation
================================================================
  Glacier data : data/glacier_inventory.csv
  …
  Runs         : 1000   Seed: 42   Years: 2000–2100
  Scenarios    : RCP2.6 RCP4.5 RCP8.5
================================================================

Running simulations…
  Scenario RCP2.6 done.
  Scenario RCP4.5 done.
  Scenario RCP8.5 done.

================================================================================
  Monte Carlo Glacier Melt Sea-Level Rise Projections
================================================================================
Scenario  Year   p05 (mm)   p50 (mm)   mean (mm)  p95 (mm)
--------------------------------------------------------------------------------
RCP2.6    2100     4.1         5.1        5.1         6.1
RCP4.5    2100     4.5         5.6        5.6         6.7
RCP8.5    2100     5.3         6.5        6.5         7.7
```

> **Note:** The values above represent the 20 reference glaciers in
> `glacier_inventory.csv`.  Global glacier contribution to sea-level rise is
> estimated at 90–200 mm by 2100 across all ~215 000 glaciers in the RGI.

---

## Running the tests

```bash
ctest --test-dir build -V
# or directly
./build/test_simulation
```

66 tests cover:
- Physical constants and unit conversions
- Statistics (mean, stddev, quantile, bootstrap CI, normal CDF/quantile)
- Linear and cubic-spline interpolation
- Glacier physics (ablation, accumulation, area–volume scaling, reset)
- Climate scenario interpolation and scenario ordering
- End-to-end Monte Carlo smoke test

---

## Physical model

### Mass balance

The specific mass balance *b* (m water equivalent yr⁻¹) is computed as:

```
b = accumulation − ablation
```

**Ablation** uses the *temperature-index* (degree-day) method (Hock 2003):

```
ablation [m w.e.] = f_M × PDD / 1000 × (ρ_ice / ρ_water)
```

where *f_M* is the degree-day melt factor (mm ice °C⁻¹ day⁻¹) and *PDD* is
the annual sum of positive degree days, estimated from the mean annual air
temperature using a sinusoidal seasonal cycle with 8 °C amplitude.

**Accumulation** is the fraction of annual precipitation falling as snow:

```
accumulation [m w.e.] = precip_annual × (1 + ΔP) × f_snow / 1000
```

### Volume and area

Volume change per year:

```
ΔV = b × A × (ρ_water / ρ_ice) × 10⁻³   [km³]
```

Glacier area is derived from volume via Bahr et al. (1997) scaling:

```
V = c_V × A^q       c_V = 0.033,  q = 1.375
```

### Sea-level equivalent

```
SLR [mm] = ΔV_ice [km³] × (ρ_ice / ρ_water) / A_ocean [km²] × 10⁶
```

### Monte Carlo uncertainty

Each replicate independently samples:

| Parameter | Distribution |
|---|---|
| Degree-day melt factor | N(nominal, 10 %) |
| Initial ice volume | N(nominal, 15 %) |
| Accumulation fraction | N(nominal, σ = 0.05) |
| Annual temperature noise | N(0, σ_scenario + 1 °C) |
| Annual precipitation noise | N(0, 8 %) |

---

## Data sources

| Dataset | Source |
|---|---|
| Glacier inventory | Randolph Glacier Inventory v6.0 (RGI Consortium 2017) |
| Ice volumes | Farinotti et al. (2019), *Nature Geoscience* |
| Temperature projections | IPCC AR6 WGI Table 4.5 (Masson-Delmotte et al. 2021) |
| Sea-level observations | Church & White (2011); Nerem et al. (2018) / CSIRO-NASA altimetry |

---

## References

- Bahr, D.B., Meier, M.F., Peckham, S.D. (1997). The physical basis of glacier
  volume-area scaling. *Journal of Geophysical Research*, 102(B9), 20355–20362.
- Farinotti, D. et al. (2019). A consensus estimate for the ice thickness
  distribution of all glaciers on Earth. *Nature Geoscience*, 12, 168–173.
- Hock, R. (2003). Temperature index melt modelling in mountain areas.
  *Journal of Hydrology*, 282(1–4), 104–115.
- IPCC (2021). Climate Change 2021: The Physical Science Basis (AR6 WGI).
  Cambridge University Press.
- RGI Consortium (2017). Randolph Glacier Inventory – A Dataset of Global
  Glacier Outlines, Version 6.0. NSIDC.
