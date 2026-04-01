#include "simulation.h"

#include "climate.h"
#include "glacier.h"
#include "statistics.h"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace montecarlo {

// ---------------------------------------------------------------------------
// Internal helpers
// ---------------------------------------------------------------------------

namespace {

/**
 * Sample a Gaussian perturbation using the Box-Muller transform.
 * Returns a draw from N(0, 1).
 */
double sampleN01(std::mt19937& rng)
{
    std::normal_distribution<double> dist(0.0, 1.0);
    return dist(rng);
}

/**
 * Perturb a single glacier's parameters for one Monte Carlo replicate.
 *
 * Each uncertain parameter is independently drawn from a truncated Gaussian:
 *   param ~ N(nominal, sigma * nominal)  clamped to [lower_frac, Inf]
 */
glacier::GlacierParams perturb(const glacier::GlacierParams& base,
                                const SimConfig& cfg,
                                std::mt19937& rng)
{
    glacier::GlacierParams p = base;

    // Melt factor: σ = ±10 % of nominal (clamped to half nominal minimum)
    p.melt_factor_mm_d_C = std::max(
        base.melt_factor_mm_d_C * 0.5,
        base.melt_factor_mm_d_C * (1.0 + cfg.sigma_melt_factor * sampleN01(rng)));

    // Initial volume: σ = ±15 % of nominal (must remain positive)
    p.initial_volume_km3 = std::max(
        base.initial_volume_km3 * 0.1,
        base.initial_volume_km3 * (1.0 + cfg.sigma_init_volume * sampleN01(rng)));

    // Recalculate initial area from the perturbed volume
    p.initial_area_km2 = std::pow(p.initial_volume_km3 / glacier::constants::BAHR_C_V,
                                   1.0 / glacier::constants::BAHR_Q);

    // Accumulation fraction: σ = ±5 % (absolute), clamped to [0.1, 1.0]
    p.accumulation_frac = std::max(0.1, std::min(1.0,
        base.accumulation_frac + 0.05 * sampleN01(rng)));

    return p;
}

} // anonymous namespace

// ---------------------------------------------------------------------------
// run
// ---------------------------------------------------------------------------

std::vector<ScenarioResult> run(const SimConfig& cfg)
{
    // --- Load data -----------------------------------------------------------
    const auto glacier_params = glacier::loadGlacierData(cfg.glacier_data_path);
    const auto scenarios      = climate::buildScenarios(cfg.climate_data_path);

    // Ensure output directory exists
    std::filesystem::create_directories(cfg.output_dir);

    std::vector<ScenarioResult> all_results;

    // --- Simulate each requested scenario ------------------------------------
    for (const climate::Scenario scen : cfg.scenarios) {
        const auto& clim = scenarios[static_cast<std::size_t>(scen)];

        // Prepare storage: for each year, store the ensemble of total SLR values
        const int n_years = cfg.end_year - cfg.start_year + 1;
        // ensemble_slr[year_idx][run_idx]
        std::vector<std::vector<double>> ensemble_slr(
            static_cast<std::size_t>(n_years),
            std::vector<double>(cfg.n_runs, 0.0));

        // Seeded RNG for reproducibility
        std::mt19937 rng(cfg.seed == 0
                         ? std::random_device{}()
                         : cfg.seed);

        // --- Monte Carlo loop ------------------------------------------------
        for (unsigned int run = 0; run < cfg.n_runs; ++run) {
            // Stochastic temperature offset for this run (inter-annual + model noise)
            // This represents unresolved internal variability beyond the scenario spread
            const double temp_noise_sd = cfg.sigma_temp;

            // Per-run precipitation scaling noise (±8 % σ, constant across time)
            const double precip_noise = cfg.sigma_precip * sampleN01(rng);

            // Accumulate total SLR over all glaciers
            double total_slr = 0.0;

            // Simulate each glacier
            for (const auto& base_params : glacier_params) {
                // Perturb physical parameters for this run
                glacier::GlacierParams pparams = perturb(base_params, cfg, rng);
                glacier::GlacierModel  model(pparams);

                // Annual integration loop
                for (int y = cfg.start_year; y <= cfg.end_year; ++y) {
                    const double year_d = static_cast<double>(y);

                    // Scenario temperature anomaly + stochastic noise
                    const double T_mean  = clim.tempAnomaly(year_d);
                    const double T_sigma = clim.tempStdDev(year_d);
                    const double T_noise = (T_sigma + temp_noise_sd) * sampleN01(rng);
                    const double T_anom  = T_mean + T_noise;

                    // Precipitation change + stochastic noise
                    const double P_frac = clim.precipChange(year_d) + precip_noise;

                    model.step(T_anom, P_frac);
                }

                total_slr += model.state().cumulative_slr_mm;
            }

            // Record total SLR for each output year by re-running the simulation
            // deterministically for this run (uses the same RNG state approach:
            // we run year-by-year and snapshot at each year).
            // Efficient approach: re-run with same seed for per-year snapshots.
            // Use a run-specific seed derived from the master seed.
            const unsigned int run_seed = cfg.seed + run + 1;
            std::mt19937 run_rng(run_seed);

            const double run_precip_noise = cfg.sigma_precip * sampleN01(run_rng);

            // Build per-glacier models with consistent perturbation
            std::vector<glacier::GlacierModel> models;
            models.reserve(glacier_params.size());
            for (const auto& base_params : glacier_params) {
                glacier::GlacierParams pparams = perturb(base_params, cfg, run_rng);
                models.emplace_back(pparams);
            }

            // Step through years and snapshot cumulative SLR
            for (int yi = 0; yi < n_years; ++yi) {
                const int y      = cfg.start_year + yi;
                const double yd  = static_cast<double>(y);
                const double T_m = clim.tempAnomaly(yd);
                const double T_s = clim.tempStdDev(yd);

                for (auto& model : models) {
                    const double T_noise = (T_s + cfg.sigma_temp) * sampleN01(run_rng);
                    const double P_frac  = clim.precipChange(yd) + run_precip_noise;
                    model.step(T_m + T_noise, P_frac);
                }

                // Sum cumulative SLR from all glaciers at this year
                double slr_at_year = 0.0;
                for (const auto& model : models)
                    slr_at_year += model.state().cumulative_slr_mm;

                ensemble_slr[static_cast<std::size_t>(yi)][run] = slr_at_year;
            }
        }

        // --- Aggregate ensemble into statistics ------------------------------
        ScenarioResult result;
        result.scenario    = scen;
        result.metric_name = "total_slr_mm";
        result.annual.reserve(static_cast<std::size_t>(n_years));

        for (int yi = 0; yi < n_years; ++yi) {
            AnnualOutput ao;
            ao.year  = cfg.start_year + yi;
            ao.stats = stats::summarize(ensemble_slr[static_cast<std::size_t>(yi)]);
            result.annual.push_back(ao);
        }

        // Write CSV
        writeResultCsv(result, cfg.output_dir);

        all_results.push_back(std::move(result));

        std::cout << "  Scenario " << climate::scenarioLabel(scen) << " done.\n";
    }

    return all_results;
}

// ---------------------------------------------------------------------------
// writeResultCsv
// ---------------------------------------------------------------------------

void writeResultCsv(const ScenarioResult& result,
                    const std::string& output_dir)
{
    const std::string filename = output_dir + "/"
        + std::string(climate::scenarioLabel(result.scenario))
        + "_" + result.metric_name + ".csv";

    std::ofstream ofs(filename);
    if (!ofs.is_open())
        throw std::runtime_error("Cannot write result file: " + filename);

    ofs << "# Monte Carlo glacier melt / sea-level rise simulation\n";
    ofs << "# Scenario: " << climate::scenarioLabel(result.scenario) << "\n";
    ofs << "# Metric:   " << result.metric_name << " (mm)\n";
    ofs << "# Columns: year, p05, p25, p50 (median), mean, p75, p95, std\n";
    ofs << "year,p05,p25,p50,mean,p75,p95,std\n";
    ofs << std::fixed << std::setprecision(4);

    for (const auto& ao : result.annual) {
        const auto& s = ao.stats;
        ofs << ao.year   << ","
            << s.p05     << ","
            << s.p25     << ","
            << s.p50     << ","
            << s.mean_   << ","
            << s.p75     << ","
            << s.p95     << ","
            << s.std_    << "\n";
    }
}

// ---------------------------------------------------------------------------
// printSummaryTable
// ---------------------------------------------------------------------------

void printSummaryTable(const std::vector<ScenarioResult>& results,
                       const std::vector<int>& years)
{
    std::cout << "\n";
    std::cout << std::string(80, '=') << "\n";
    std::cout << "  Monte Carlo Glacier Melt Sea-Level Rise Projections\n";
    std::cout << "  Metric: cumulative sea-level rise contribution (mm)\n";
    std::cout << std::string(80, '=') << "\n";
    std::cout << std::left
              << std::setw(10) << "Scenario"
              << std::setw(8)  << "Year"
              << std::setw(12) << "p05 (mm)"
              << std::setw(12) << "p50 (mm)"
              << std::setw(12) << "mean (mm)"
              << std::setw(12) << "p95 (mm)"
              << "\n";
    std::cout << std::string(80, '-') << "\n";

    for (const auto& res : results) {
        for (int yr : years) {
            // Find the AnnualOutput for this year
            auto it = std::find_if(res.annual.begin(), res.annual.end(),
                                   [yr](const AnnualOutput& ao) {
                                       return ao.year == yr;
                                   });
            if (it == res.annual.end()) continue;

            const auto& s = it->stats;
            std::cout << std::fixed << std::setprecision(1)
                      << std::left
                      << std::setw(10) << climate::scenarioLabel(res.scenario)
                      << std::setw(8)  << yr
                      << std::setw(12) << s.p05
                      << std::setw(12) << s.p50
                      << std::setw(12) << s.mean_
                      << std::setw(12) << s.p95
                      << "\n";
        }
        std::cout << std::string(80, '-') << "\n";
    }
}

} // namespace montecarlo
