#pragma once

#include "climate.h"
#include "glacier.h"
#include "statistics.h"

#include <string>
#include <vector>

namespace montecarlo {

// ---------------------------------------------------------------------------
// Configuration
// ---------------------------------------------------------------------------

/**
 * Parameters that control the Monte Carlo simulation.
 */
struct SimConfig {
    // Time range
    int start_year      = 2000;  ///< First simulation year
    int end_year        = 2100;  ///< Last simulation year (inclusive)

    // Number of Monte Carlo replicates
    unsigned int n_runs = 10000;

    // Reproducibility seed (0 = use a non-deterministic seed)
    unsigned int seed   = 42;

    // Parameter perturbation scales (relative to nominal values)
    double sigma_melt_factor    = 0.10; ///< ±10 % std-dev on degree-day factor
    double sigma_temp           = 1.0;  ///< Additional stochastic temp. noise (°C σ)
    double sigma_precip         = 0.08; ///< ±8 % std-dev on precipitation change
    double sigma_init_volume    = 0.15; ///< ±15 % std-dev on initial volume

    // Scenarios to simulate (subset of {RCP26, RCP45, RCP85})
    std::vector<climate::Scenario> scenarios = {
        climate::Scenario::RCP26,
        climate::Scenario::RCP45,
        climate::Scenario::RCP85
    };

    // Paths to input data files (can be overridden by CLI flags)
    std::string glacier_data_path     = "data/glacier_inventory.csv";
    std::string climate_data_path     = "data/climate_projections.csv";
    std::string output_dir            = "results";
};

// ---------------------------------------------------------------------------
// Per-year aggregate output
// ---------------------------------------------------------------------------

/**
 * Summary statistics for the ensemble of Monte Carlo runs at a single year,
 * for a single scenario and metric (e.g. total sea-level rise contribution).
 */
struct AnnualOutput {
    int                year;
    stats::SummaryStats stats;
};

// ---------------------------------------------------------------------------
// Full simulation result
// ---------------------------------------------------------------------------

/**
 * Complete result for one scenario and one metric, spanning all simulated years.
 */
struct ScenarioResult {
    climate::Scenario        scenario;
    std::string              metric_name;  ///< e.g. "total_slr_mm"
    std::vector<AnnualOutput> annual;       ///< One entry per simulated year
};

// ---------------------------------------------------------------------------
// Monte Carlo engine
// ---------------------------------------------------------------------------

/**
 * Run the full Monte Carlo glacier melt / sea-level rise simulation.
 *
 * For each scenario the function:
 *   1. Loads glacier parameters and climate projections.
 *   2. Draws n_runs sets of perturbed parameters from Gaussian distributions.
 *   3. Integrates each glacier's mass balance year-by-year.
 *   4. Aggregates the ensemble into percentile statistics.
 *   5. Writes per-scenario CSV result files to cfg.output_dir.
 *
 * @param cfg   Simulation configuration.
 * @return      Vector of ScenarioResult (one per requested scenario × metric).
 */
std::vector<ScenarioResult> run(const SimConfig& cfg);

/**
 * Write a ScenarioResult to a CSV file.
 *
 * File format:
 *   year,p05,p25,p50,mean,p75,p95,std
 *
 * @param result      The scenario result to write.
 * @param output_dir  Directory where the file will be created.
 * @throws std::runtime_error if the file cannot be opened.
 */
void writeResultCsv(const ScenarioResult& result,
                    const std::string& output_dir);

/**
 * Print a concise summary table to stdout.
 *
 * @param results  All scenario results returned by run().
 * @param years    Representative years to show (e.g. {2030, 2050, 2100}).
 */
void printSummaryTable(const std::vector<ScenarioResult>& results,
                       const std::vector<int>& years = {2030, 2050, 2100});

} // namespace montecarlo
