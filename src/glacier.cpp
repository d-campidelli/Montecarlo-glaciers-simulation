#include "glacier.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>

namespace glacier {

// ---------------------------------------------------------------------------
// GlacierModel
// ---------------------------------------------------------------------------

GlacierModel::GlacierModel(const GlacierParams& params)
    : params_(params)
{
    reset();
}

void GlacierModel::reset()
{
    state_.year               = 0.0;
    state_.volume_km3         = params_.initial_volume_km3;
    state_.area_km2           = params_.initial_area_km2;
    state_.mass_balance_mwe   = 0.0;
    state_.ablation_mwe       = 0.0;
    state_.accumulation_mwe   = 0.0;
    state_.cumulative_slr_mm  = 0.0;
}

// ---------------------------------------------------------------------------
// Area–volume scaling (Bahr et al. 1997)
// V = c_V * A^q  =>  A = (V / c_V)^(1/q)
// ---------------------------------------------------------------------------
double GlacierModel::areaFromVolume(double volume_km3)
{
    if (volume_km3 <= 0.0) return 0.0;
    return std::pow(volume_km3 / constants::BAHR_C_V,
                    1.0 / constants::BAHR_Q);
}

// ---------------------------------------------------------------------------
// Ablation model (temperature index / degree-day method)
//
// The melt factor converts positive degree days to melt depth (mm ice).
// Mean annual melt temperature is estimated as:
//   T_melt = T_baseline + temp_anomaly_C
// Positive degree days (PDD) integrate max(T, 0) over the year.
// A simple sinusoidal model gives:  PDD ≈ max(T_annual, 0) * days/year
// plus a seasonality correction when T_annual is negative.
//
// Reference: Hock (2003), J. Hydrology 282, 104–115.
// ---------------------------------------------------------------------------
double GlacierModel::computeAblation(double temp_anomaly_C) const
{
    const double T = params_.temp_baseline_C + temp_anomaly_C;

    // Estimate positive degree days using a sinusoidal seasonal temperature
    // cycle.  Amplitude is assumed to be 8 °C (temperate/polar average).
    const double amp  = 8.0;  // seasonal amplitude (°C)
    double pdd = 0.0;

    if (T - amp >= 0.0) {
        // Always above freezing
        pdd = T * constants::DAYS_PER_YEAR;
    } else if (T + amp <= 0.0) {
        // Always below freezing – no melt
        pdd = 0.0;
    } else {
        // Part of the year above freezing; integrate sinusoidal cycle
        // T(t) = T + amp * sin(2π t / 365)
        // PDD = integral of max(T(t), 0) dt over [0, 365]
        const double theta = std::acos(-T / amp);          // half-period above 0
        pdd = (T * (2.0 * theta)
               + 2.0 * amp * std::sin(theta))
              * constants::DAYS_PER_YEAR / (2.0 * M_PI);
    }

    // melt (mm ice) = PDD * melt_factor
    const double melt_mm_ice = pdd * params_.melt_factor_mm_d_C;

    // Convert mm ice → m w.e.  (density ratio ice/water = 0.917)
    return melt_mm_ice * 1.0e-3 * (constants::ICE_DENSITY_KG_M3
                                    / constants::WATER_DENSITY_KG_M3);
}

// ---------------------------------------------------------------------------
// Accumulation model
//
// Annual accumulation = annual precipitation × snow fraction.
// The precipitation is scaled by (1 + precip_change_frac).
// ---------------------------------------------------------------------------
double GlacierModel::computeAccumulation(double precip_change_frac) const
{
    const double precip_mwe = params_.precip_annual_mm
                              * (1.0 + precip_change_frac)
                              * 1.0e-3;  // mm → m
    return precip_mwe * params_.accumulation_frac;
}

// ---------------------------------------------------------------------------
// Time step
// ---------------------------------------------------------------------------
GlacierState GlacierModel::step(double temp_anomaly_C, double precip_change_frac)
{
    if (state_.volume_km3 <= 0.0) {
        // Glacier fully melted
        state_.mass_balance_mwe  = 0.0;
        state_.ablation_mwe      = 0.0;
        state_.accumulation_mwe  = 0.0;
        state_.year             += 1.0;
        return state_;
    }

    const double ablation_mwe      = computeAblation(temp_anomaly_C);
    const double accumulation_mwe  = computeAccumulation(precip_change_frac);
    const double mb_mwe            = accumulation_mwe - ablation_mwe;

    // Volume change: dV = mb [m w.e.] × area [km²] × (water/ice density) × 1e-3 [km/m]
    // Units: m_we * km² * (density ratio) * 1e-3  →  km³
    const double density_ratio = constants::WATER_DENSITY_KG_M3
                                  / constants::ICE_DENSITY_KG_M3;
    const double dV_km3 = mb_mwe * state_.area_km2 * density_ratio * 1.0e-3;

    const double new_volume = std::max(0.0, state_.volume_km3 + dV_km3);

    // Sea-level equivalent of volume loss (positive = sea level rises)
    const double volume_lost_km3 = state_.volume_km3 - new_volume;
    const double slr_mm = volume_lost_km3 * constants::MM_SLR_PER_KM3_ICE;

    // Update state
    state_.year             += 1.0;
    state_.volume_km3        = new_volume;
    state_.area_km2          = areaFromVolume(new_volume);
    state_.mass_balance_mwe  = mb_mwe;
    state_.ablation_mwe      = ablation_mwe;
    state_.accumulation_mwe  = accumulation_mwe;
    state_.cumulative_slr_mm += slr_mm;

    return state_;
}

// ---------------------------------------------------------------------------
// CSV loader
// ---------------------------------------------------------------------------

std::vector<GlacierParams> loadGlacierData(const std::string& filepath)
{
    std::ifstream file(filepath);
    if (!file.is_open())
        throw std::runtime_error("Cannot open glacier data file: " + filepath);

    std::vector<GlacierParams> glaciers;
    std::string line;

    while (std::getline(file, line)) {
        // Skip blank lines and comments (lines starting with '#')
        if (line.empty() || line[0] == '#') continue;

        // Skip the header row
        if (line.find("name,") == 0) continue;

        std::istringstream ss(line);
        std::string token;
        GlacierParams p;

        try {
            std::getline(ss, p.name,   ',');
            std::getline(ss, p.region, ',');

            std::getline(ss, token, ','); p.rgi_region          = std::stoi(token);
            std::getline(ss, token, ','); p.latitude_deg        = std::stod(token);
            std::getline(ss, token, ','); p.longitude_deg       = std::stod(token);
            std::getline(ss, token, ','); p.mean_elevation_m    = std::stod(token);
            std::getline(ss, token, ','); p.initial_area_km2    = std::stod(token);
            std::getline(ss, token, ','); p.initial_volume_km3  = std::stod(token);
            std::getline(ss, token, ','); p.melt_factor_mm_d_C  = std::stod(token);
            std::getline(ss, token, ','); p.precip_annual_mm    = std::stod(token);
            std::getline(ss, token, ','); p.temp_baseline_C     = std::stod(token);
            std::getline(ss, token, ','); p.accumulation_frac   = std::stod(token);
        } catch (const std::exception& e) {
            throw std::runtime_error(
                std::string("Malformed glacier data row: \"") + line + "\": " + e.what());
        }

        glaciers.push_back(std::move(p));
    }

    if (glaciers.empty())
        throw std::runtime_error("No glacier records found in: " + filepath);

    return glaciers;
}

} // namespace glacier
