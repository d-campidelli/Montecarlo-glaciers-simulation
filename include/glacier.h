#pragma once

#include <string>
#include <vector>

namespace glacier {

// ---------------------------------------------------------------------------
// Physical constants
// ---------------------------------------------------------------------------
namespace constants {
    /// Ice density (kg m⁻³)
    constexpr double ICE_DENSITY_KG_M3      = 917.0;
    /// Fresh water density (kg m⁻³)
    constexpr double WATER_DENSITY_KG_M3    = 1000.0;
    /// Ocean surface area (km²)
    constexpr double OCEAN_AREA_KM2         = 361.9e6;
    /// Sea-level rise equivalent: mm per km³ of ice melted
    /// = (ice_density / water_density) / ocean_area_km2 * 1e6  [km² → mm]
    constexpr double MM_SLR_PER_KM3_ICE     = (ICE_DENSITY_KG_M3 / WATER_DENSITY_KG_M3)
                                               / OCEAN_AREA_KM2 * 1.0e6;
    /// Bahr et al. (1997) area–volume scaling: V = c_V × A^q  (V in km³, A in km²)
    constexpr double BAHR_C_V               = 0.033;   ///< scaling coefficient
    constexpr double BAHR_Q                 = 1.375;   ///< scaling exponent
    /// Days per year
    constexpr double DAYS_PER_YEAR          = 365.25;
} // namespace constants

// ---------------------------------------------------------------------------
// Data structures
// ---------------------------------------------------------------------------

/**
 * Fixed parameters that describe a single reference glacier.
 * Values are read once from the glacier inventory CSV and never mutated.
 */
struct GlacierParams {
    std::string name;               ///< Glacier name
    std::string region;             ///< Geographic region (e.g. "European Alps")
    int         rgi_region;         ///< RGI first-order region code
    double      latitude_deg;       ///< Centroid latitude (°, positive = N)
    double      longitude_deg;      ///< Centroid longitude (°, positive = E)
    double      mean_elevation_m;   ///< Mean glacier elevation (m a.s.l.)
    double      initial_area_km2;   ///< Reference area ~2000 CE (km²)
    double      initial_volume_km3; ///< Reference ice volume ~2000 CE (km³)
    double      melt_factor_mm_d_C; ///< Degree-day melt factor (mm ice °C⁻¹ day⁻¹)
    double      precip_annual_mm;   ///< Mean annual precipitation (mm w.e.)
    double      temp_baseline_C;    ///< Mean annual air temperature at mean elevation (°C)
    double      accumulation_frac;  ///< Fraction of precipitation accumulating as snow
};

/**
 * Mutable state of a glacier at a single annual time step.
 */
struct GlacierState {
    double year;                ///< Simulation year
    double volume_km3;          ///< Current ice volume (km³)
    double area_km2;            ///< Current glacier area (km²)
    double mass_balance_mwe;    ///< Annual specific mass balance (m water equivalent)
    double ablation_mwe;        ///< Annual ablation (m water equivalent, positive)
    double accumulation_mwe;    ///< Annual accumulation (m water equivalent, positive)
    double cumulative_slr_mm;   ///< Cumulative sea-level rise contribution (mm)
};

// ---------------------------------------------------------------------------
// Glacier physics model
// ---------------------------------------------------------------------------

/**
 * Temperature-index (degree-day) glacier mass balance model with
 * area–volume scaling (Bahr et al. 1997).
 *
 * Reference: Hock (2003) – Temperature index melt modelling in mountain areas.
 *            Journal of Hydrology 282(1-4), 104–115.
 */
class GlacierModel {
public:
    explicit GlacierModel(const GlacierParams& params);

    /**
     * Advance the glacier model by one year.
     *
     * @param temp_anomaly_C     Temperature anomaly above the baseline (°C).
     * @param precip_change_frac Fractional change in precipitation (e.g. 0.05 = +5 %).
     * @return Updated glacier state after the time step.
     */
    GlacierState step(double temp_anomaly_C, double precip_change_frac);

    /// Reset to initial conditions (volume, area, cumulative SLR = 0).
    void reset();

    const GlacierParams& params() const { return params_; }
    const GlacierState&  state()  const { return state_; }

private:
    GlacierParams params_;
    GlacierState  state_;

    /// Compute annual ablation (m w.e.) given temperature anomaly.
    double computeAblation(double temp_anomaly_C) const;
    /// Compute annual accumulation (m w.e.) given precipitation change.
    double computeAccumulation(double precip_change_frac) const;
    /// Derive glacier area from volume via Bahr et al. scaling.
    static double areaFromVolume(double volume_km3);
};

// ---------------------------------------------------------------------------
// I/O helpers
// ---------------------------------------------------------------------------

/**
 * Load glacier parameters from a CSV file produced in the same format as
 * data/glacier_inventory.csv.
 *
 * @param filepath Path to the CSV file.
 * @return Vector of GlacierParams (one entry per non-comment, non-header row).
 * @throws std::runtime_error if the file cannot be opened or is malformed.
 */
std::vector<GlacierParams> loadGlacierData(const std::string& filepath);

} // namespace glacier
