#include "simulation.h"
#include "climate.h"
#include "glacier.h"

#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>

// ---------------------------------------------------------------------------
// Helper: print usage
// ---------------------------------------------------------------------------
static void printUsage(const char* program)
{
    std::cerr
        << "Usage: " << program << " [options]\n"
        << "\n"
        << "Options:\n"
        << "  --glacier-data  <path>   Path to glacier inventory CSV\n"
        << "                           (default: data/glacier_inventory.csv)\n"
        << "  --climate-data  <path>   Path to climate projections CSV\n"
        << "                           (default: data/climate_projections.csv)\n"
        << "  --output-dir    <path>   Directory for result CSVs\n"
        << "                           (default: results)\n"
        << "  --runs          <n>      Number of Monte Carlo replicates\n"
        << "                           (default: 10000)\n"
        << "  --seed          <n>      RNG seed for reproducibility (0 = random)\n"
        << "                           (default: 42)\n"
        << "  --start-year    <year>   First simulation year (default: 2000)\n"
        << "  --end-year      <year>   Last  simulation year (default: 2100)\n"
        << "  --scenario      <name>   Scenario to run: rcp26, rcp45, rcp85, all\n"
        << "                           (default: all)\n"
        << "  --help                   Show this help message\n"
        << "\n"
        << "Output:\n"
        << "  Per-scenario CSV files in <output-dir>/<SCENARIO>_total_slr_mm.csv\n"
        << "  Columns: year, p05, p25, p50, mean, p75, p95, std (all in mm)\n"
        << "\n"
        << "Example:\n"
        << "  " << program << " --runs 5000 --seed 123 --output-dir results/\n";
}

// ---------------------------------------------------------------------------
// Helper: parse a string to unsigned int
// ---------------------------------------------------------------------------
static unsigned int parseUInt(const std::string& s, const char* flag)
{
    try {
        const long v = std::stol(s);
        if (v < 0)
            throw std::range_error("negative");
        return static_cast<unsigned int>(v);
    } catch (...) {
        throw std::invalid_argument(
            std::string("Invalid value for ") + flag + ": \"" + s + "\"");
    }
}

// ---------------------------------------------------------------------------
// main
// ---------------------------------------------------------------------------
int main(int argc, char* argv[])
{
    montecarlo::SimConfig cfg;

    // -----------------------------------------------------------------------
    // Parse command-line arguments
    // -----------------------------------------------------------------------
    for (int i = 1; i < argc; ++i) {
        const std::string arg(argv[i]);

        if (arg == "--help" || arg == "-h") {
            printUsage(argv[0]);
            return EXIT_SUCCESS;
        }

        // Flags that consume the next token
        auto nextArg = [&](const char* flag) -> std::string {
            if (i + 1 >= argc)
                throw std::invalid_argument(
                    std::string(flag) + " requires an argument");
            return std::string(argv[++i]);
        };

        if      (arg == "--glacier-data") cfg.glacier_data_path = nextArg("--glacier-data");
        else if (arg == "--climate-data") cfg.climate_data_path = nextArg("--climate-data");
        else if (arg == "--output-dir")   cfg.output_dir        = nextArg("--output-dir");
        else if (arg == "--runs")         cfg.n_runs            = parseUInt(nextArg("--runs"),       "--runs");
        else if (arg == "--seed")         cfg.seed              = parseUInt(nextArg("--seed"),       "--seed");
        else if (arg == "--start-year") {
            const std::string v = nextArg("--start-year");
            cfg.start_year = std::stoi(v);
        }
        else if (arg == "--end-year") {
            const std::string v = nextArg("--end-year");
            cfg.end_year = std::stoi(v);
        }
        else if (arg == "--scenario") {
            const std::string v = nextArg("--scenario");
            if      (v == "rcp26") cfg.scenarios = {climate::Scenario::RCP26};
            else if (v == "rcp45") cfg.scenarios = {climate::Scenario::RCP45};
            else if (v == "rcp85") cfg.scenarios = {climate::Scenario::RCP85};
            else if (v == "all")   cfg.scenarios = {climate::Scenario::RCP26,
                                                     climate::Scenario::RCP45,
                                                     climate::Scenario::RCP85};
            else
                throw std::invalid_argument("Unknown scenario: \"" + v
                    + "\". Choose one of: rcp26, rcp45, rcp85, all");
        }
        else {
            throw std::invalid_argument("Unknown option: \"" + arg + "\"");
        }
    }

    // -----------------------------------------------------------------------
    // Validate configuration
    // -----------------------------------------------------------------------
    if (cfg.start_year >= cfg.end_year)
        throw std::invalid_argument("--start-year must be less than --end-year");
    if (cfg.n_runs == 0)
        throw std::invalid_argument("--runs must be greater than zero");

    // -----------------------------------------------------------------------
    // Print banner
    // -----------------------------------------------------------------------
    std::cout
        << "================================================================\n"
        << "  Monte Carlo Glacier Melt / Sea-Level Rise Simulation\n"
        << "================================================================\n"
        << "  Glacier data : " << cfg.glacier_data_path << "\n"
        << "  Climate data : " << cfg.climate_data_path << "\n"
        << "  Output dir   : " << cfg.output_dir        << "\n"
        << "  Runs         : " << cfg.n_runs            << "\n"
        << "  Seed         : " << cfg.seed              << "\n"
        << "  Years        : " << cfg.start_year << " – " << cfg.end_year << "\n"
        << "  Scenarios    : ";
    for (const auto s : cfg.scenarios)
        std::cout << climate::scenarioLabel(s) << " ";
    std::cout << "\n"
              << "================================================================\n"
              << "\nRunning simulations…\n";

    // -----------------------------------------------------------------------
    // Run Monte Carlo simulation
    // -----------------------------------------------------------------------
    try {
        const auto results = montecarlo::run(cfg);

        // Print summary table to stdout
        montecarlo::printSummaryTable(results, {2030, 2050, 2075, 2100});

        std::cout << "\nResult files written to: " << cfg.output_dir << "/\n";

    } catch (const std::exception& e) {
        std::cerr << "\nError: " << e.what() << "\n";
        return EXIT_FAILURE;
    }

    return EXIT_SUCCESS;
}
