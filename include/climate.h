#pragma once

#include <array>
#include <string>
#include <vector>

namespace climate {

// ---------------------------------------------------------------------------
// Scenario identifiers
// ---------------------------------------------------------------------------

enum class Scenario {
    RCP26 = 0,  ///< Low-emissions pathway (~+1.5 °C by 2100)
    RCP45 = 1,  ///< Intermediate pathway  (~+2.4 °C by 2100)
    RCP85 = 2   ///< High-emissions pathway (~+4.8 °C by 2100)
};

constexpr int NUM_SCENARIOS = 3;

/// Human-readable label for a scenario.
const char* scenarioLabel(Scenario s);

// ---------------------------------------------------------------------------
// Per-year projection record
// ---------------------------------------------------------------------------

/**
 * IPCC AR6 temperature and precipitation projection for a single year
 * under all three scenarios.  Values are relative to the 1850–1900
 * pre-industrial baseline.
 */
struct ProjectionRecord {
    int    year;

    // Temperature anomaly (°C) — mean and 5th/95th percentiles
    double rcp26_mean,  rcp26_p05,  rcp26_p95;
    double rcp45_mean,  rcp45_p05,  rcp45_p95;
    double rcp85_mean,  rcp85_p05,  rcp85_p95;

    // Global mean precipitation change (fraction) for each scenario
    double precip_rcp26, precip_rcp45, precip_rcp85;
};

// ---------------------------------------------------------------------------
// Climate scenario model
// ---------------------------------------------------------------------------

/**
 * Provides temperature anomaly and precipitation projections for a given
 * year and scenario, with configurable uncertainty spread.
 *
 * Values between data years are linearly interpolated.
 */
class ClimateScenario {
public:
    /**
     * Construct a ClimateScenario from a projection dataset.
     *
     * @param records     Sorted (ascending year) projection records.
     * @param scenario    Which emissions pathway to use.
     */
    ClimateScenario(std::vector<ProjectionRecord> records, Scenario scenario);

    /**
     * Best-estimate temperature anomaly (°C) for the given year.
     */
    double tempAnomaly(double year) const;

    /**
     * Standard deviation of temperature anomaly implied by the 5th–95th
     * percentile range of the scenario (assumes Gaussian distribution).
     */
    double tempStdDev(double year) const;

    /**
     * Best-estimate fractional precipitation change for the given year.
     */
    double precipChange(double year) const;

    Scenario scenario() const { return scenario_; }

private:
    std::vector<ProjectionRecord> records_;
    Scenario scenario_;

    /// Linearly interpolate a value from the records.
    double interpolate(double year,
                       double ProjectionRecord::*meanField,
                       double ProjectionRecord::*p05Field,
                       double ProjectionRecord::*p95Field,
                       double* stddev_out = nullptr) const;
};

// ---------------------------------------------------------------------------
// I/O helpers
// ---------------------------------------------------------------------------

/**
 * Load projection records from a CSV file in the same format as
 * data/climate_projections.csv.
 *
 * @throws std::runtime_error if the file cannot be opened or is malformed.
 */
std::vector<ProjectionRecord> loadClimateProjections(const std::string& filepath);

/**
 * Build a ClimateScenario object for each of the three RCP pathways
 * from the given file.
 */
std::array<ClimateScenario, NUM_SCENARIOS>
buildScenarios(const std::string& filepath);

} // namespace climate
