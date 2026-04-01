#include "climate.h"

#include <array>
#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>

namespace climate {

// ---------------------------------------------------------------------------
// scenarioLabel
// ---------------------------------------------------------------------------

const char* scenarioLabel(Scenario s)
{
    switch (s) {
        case Scenario::RCP26: return "RCP2.6";
        case Scenario::RCP45: return "RCP4.5";
        case Scenario::RCP85: return "RCP8.5";
    }
    return "Unknown";
}

// ---------------------------------------------------------------------------
// ClimateScenario – construction
// ---------------------------------------------------------------------------

ClimateScenario::ClimateScenario(std::vector<ProjectionRecord> records,
                                 Scenario scenario)
    : records_(std::move(records))
    , scenario_(scenario)
{
    if (records_.empty())
        throw std::invalid_argument("ClimateScenario: empty records vector");
}

// ---------------------------------------------------------------------------
// ClimateScenario – interpolation helper
// ---------------------------------------------------------------------------

double ClimateScenario::interpolate(
    double year,
    double ProjectionRecord::*meanField,
    double ProjectionRecord::*p05Field,
    double ProjectionRecord::*p95Field,
    double* stddev_out) const
{
    // Find bracketing records
    const std::size_t n = records_.size();

    // Clamp to data range
    if (year <= records_.front().year) {
        if (stddev_out) {
            const double spread = records_.front().*p95Field
                                  - records_.front().*p05Field;
            *stddev_out = spread / (2.0 * 1.645);  // 90 % CI → σ (Gaussian)
        }
        return records_.front().*meanField;
    }
    if (year >= records_.back().year) {
        if (stddev_out) {
            const double spread = records_.back().*p95Field
                                  - records_.back().*p05Field;
            *stddev_out = spread / (2.0 * 1.645);
        }
        return records_.back().*meanField;
    }

    // Binary search for the left bracket
    std::size_t lo = 0, hi = n - 1;
    while (hi - lo > 1) {
        const std::size_t mid = (lo + hi) / 2;
        if (records_[mid].year <= year) lo = mid;
        else                            hi = mid;
    }

    // Linear interpolation in year
    const double t = (year - records_[lo].year)
                   / (records_[hi].year - records_[lo].year);

    const double m_lo = records_[lo].*meanField;
    const double m_hi = records_[hi].*meanField;
    const double mean_val = m_lo + t * (m_hi - m_lo);

    if (stddev_out) {
        // Interpolate 90 % CI and convert to σ
        const double spread_lo = records_[lo].*p95Field - records_[lo].*p05Field;
        const double spread_hi = records_[hi].*p95Field - records_[hi].*p05Field;
        const double spread    = spread_lo + t * (spread_hi - spread_lo);
        *stddev_out = spread / (2.0 * 1.645);
    }

    return mean_val;
}

// ---------------------------------------------------------------------------
// ClimateScenario – public query methods
// ---------------------------------------------------------------------------

double ClimateScenario::tempAnomaly(double year) const
{
    switch (scenario_) {
        case Scenario::RCP26:
            return interpolate(year,
                               &ProjectionRecord::rcp26_mean,
                               &ProjectionRecord::rcp26_p05,
                               &ProjectionRecord::rcp26_p95);
        case Scenario::RCP45:
            return interpolate(year,
                               &ProjectionRecord::rcp45_mean,
                               &ProjectionRecord::rcp45_p05,
                               &ProjectionRecord::rcp45_p95);
        case Scenario::RCP85:
            return interpolate(year,
                               &ProjectionRecord::rcp85_mean,
                               &ProjectionRecord::rcp85_p05,
                               &ProjectionRecord::rcp85_p95);
    }
    return 0.0;
}

double ClimateScenario::tempStdDev(double year) const
{
    double sigma = 0.0;
    switch (scenario_) {
        case Scenario::RCP26:
            interpolate(year,
                        &ProjectionRecord::rcp26_mean,
                        &ProjectionRecord::rcp26_p05,
                        &ProjectionRecord::rcp26_p95,
                        &sigma);
            break;
        case Scenario::RCP45:
            interpolate(year,
                        &ProjectionRecord::rcp45_mean,
                        &ProjectionRecord::rcp45_p05,
                        &ProjectionRecord::rcp45_p95,
                        &sigma);
            break;
        case Scenario::RCP85:
            interpolate(year,
                        &ProjectionRecord::rcp85_mean,
                        &ProjectionRecord::rcp85_p05,
                        &ProjectionRecord::rcp85_p95,
                        &sigma);
            break;
    }
    return sigma;
}

double ClimateScenario::precipChange(double year) const
{
    // Precipitation change uses only a mean field; compute via simple
    // piecewise-linear interpolation on the relevant precip column.
    const std::size_t n = records_.size();
    if (year <= records_.front().year) {
        switch (scenario_) {
            case Scenario::RCP26: return records_.front().precip_rcp26;
            case Scenario::RCP45: return records_.front().precip_rcp45;
            case Scenario::RCP85: return records_.front().precip_rcp85;
        }
    }
    if (year >= records_.back().year) {
        switch (scenario_) {
            case Scenario::RCP26: return records_.back().precip_rcp26;
            case Scenario::RCP45: return records_.back().precip_rcp45;
            case Scenario::RCP85: return records_.back().precip_rcp85;
        }
    }

    std::size_t lo = 0, hi = n - 1;
    while (hi - lo > 1) {
        const std::size_t mid = (lo + hi) / 2;
        if (records_[mid].year <= year) lo = mid;
        else                            hi = mid;
    }
    const double t = (year - records_[lo].year)
                   / (records_[hi].year - records_[lo].year);

    switch (scenario_) {
        case Scenario::RCP26:
            return records_[lo].precip_rcp26
                   + t * (records_[hi].precip_rcp26 - records_[lo].precip_rcp26);
        case Scenario::RCP45:
            return records_[lo].precip_rcp45
                   + t * (records_[hi].precip_rcp45 - records_[lo].precip_rcp45);
        case Scenario::RCP85:
            return records_[lo].precip_rcp85
                   + t * (records_[hi].precip_rcp85 - records_[lo].precip_rcp85);
    }
    return 0.0;
}

// ---------------------------------------------------------------------------
// CSV loader
// ---------------------------------------------------------------------------

std::vector<ProjectionRecord> loadClimateProjections(const std::string& filepath)
{
    std::ifstream file(filepath);
    if (!file.is_open())
        throw std::runtime_error("Cannot open climate projections file: " + filepath);

    std::vector<ProjectionRecord> records;
    std::string line;

    while (std::getline(file, line)) {
        if (line.empty() || line[0] == '#') continue;
        if (line.find("year,") == 0) continue;   // header

        std::istringstream ss(line);
        std::string token;
        ProjectionRecord r;

        try {
            std::getline(ss, token, ','); r.year         = std::stoi(token);
            std::getline(ss, token, ','); r.rcp26_mean   = std::stod(token);
            std::getline(ss, token, ','); r.rcp26_p05    = std::stod(token);
            std::getline(ss, token, ','); r.rcp26_p95    = std::stod(token);
            std::getline(ss, token, ','); r.rcp45_mean   = std::stod(token);
            std::getline(ss, token, ','); r.rcp45_p05    = std::stod(token);
            std::getline(ss, token, ','); r.rcp45_p95    = std::stod(token);
            std::getline(ss, token, ','); r.rcp85_mean   = std::stod(token);
            std::getline(ss, token, ','); r.rcp85_p05    = std::stod(token);
            std::getline(ss, token, ','); r.rcp85_p95    = std::stod(token);
            std::getline(ss, token, ','); r.precip_rcp26 = std::stod(token);
            std::getline(ss, token, ','); r.precip_rcp45 = std::stod(token);
            std::getline(ss, token, ','); r.precip_rcp85 = std::stod(token);
        } catch (const std::exception& e) {
            throw std::runtime_error(
                std::string("Malformed climate projection row: \"")
                + line + "\": " + e.what());
        }

        records.push_back(r);
    }

    if (records.empty())
        throw std::runtime_error("No projection records found in: " + filepath);

    return records;
}

// ---------------------------------------------------------------------------
// buildScenarios
// ---------------------------------------------------------------------------

std::array<ClimateScenario, NUM_SCENARIOS>
buildScenarios(const std::string& filepath)
{
    auto records = loadClimateProjections(filepath);
    return {
        ClimateScenario(records, Scenario::RCP26),
        ClimateScenario(records, Scenario::RCP45),
        ClimateScenario(records, Scenario::RCP85)
    };
}

} // namespace climate
