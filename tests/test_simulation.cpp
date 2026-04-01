/**
 * Unit tests for the Monte Carlo glacier simulation.
 *
 * Uses a minimal hand-rolled test framework (no external dependencies)
 * so the suite can be built alongside the main project without extra setup.
 *
 * Build:  cmake --build build && ctest --test-dir build -V
 */

#include "climate.h"
#include "glacier.h"
#include "interpolation.h"
#include "simulation.h"
#include "statistics.h"

#include <cassert>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

// ---------------------------------------------------------------------------
// Minimal test framework
// ---------------------------------------------------------------------------

static int g_pass = 0;
static int g_fail = 0;

#define CHECK(cond)                                             \
    do {                                                        \
        if (cond) {                                             \
            ++g_pass;                                           \
        } else {                                                \
            ++g_fail;                                           \
            std::cerr << "FAIL  " << __FILE__ << ":" << __LINE__ \
                      << "  " << #cond << "\n";                 \
        }                                                       \
    } while (false)

#define CHECK_NEAR(a, b, eps)                                        \
    do {                                                             \
        const double _a = (a), _b = (b);                            \
        if (std::abs(_a - _b) <= (eps)) {                           \
            ++g_pass;                                               \
        } else {                                                     \
            ++g_fail;                                               \
            std::cerr << "FAIL  " << __FILE__ << ":" << __LINE__    \
                      << "  |" << #a << " - " << #b << "| = "      \
                      << std::abs(_a - _b) << " > " << (eps) << "\n"; \
        }                                                           \
    } while (false)

#define CHECK_THROWS(expr)                                      \
    do {                                                        \
        bool _threw = false;                                    \
        try { (expr); } catch (...) { _threw = true; }         \
        if (_threw) {                                           \
            ++g_pass;                                           \
        } else {                                                \
            ++g_fail;                                           \
            std::cerr << "FAIL  " << __FILE__ << ":" << __LINE__ \
                      << "  expected exception from: " << #expr << "\n"; \
        }                                                       \
    } while (false)

// ---------------------------------------------------------------------------
// Physical constants
// ---------------------------------------------------------------------------

static void test_constants()
{
    // 1 km³ ice → ~0.00253 mm SLR  (rough check)
    CHECK(glacier::constants::MM_SLR_PER_KM3_ICE > 0.0020);
    CHECK(glacier::constants::MM_SLR_PER_KM3_ICE < 0.0030);

    // Bahr scaling exponent
    CHECK_NEAR(glacier::constants::BAHR_Q, 1.375, 1e-9);
}

// ---------------------------------------------------------------------------
// statistics module
// ---------------------------------------------------------------------------

static void test_statistics_mean()
{
    const std::vector<double> v = {1.0, 2.0, 3.0, 4.0, 5.0};
    CHECK_NEAR(stats::mean(v), 3.0, 1e-12);
}

static void test_statistics_stddev()
{
    const std::vector<double> v = {2.0, 4.0, 4.0, 4.0, 5.0, 5.0, 7.0, 9.0};
    // Population stddev = 2.0
    CHECK_NEAR(stats::stddev(v), 2.0, 1e-10);
}

static void test_statistics_quantile()
{
    std::vector<double> v = {3.0, 1.0, 4.0, 1.0, 5.0, 9.0, 2.0, 6.0};
    CHECK_NEAR(stats::quantile(v, 0.0),  1.0,  1e-12);
    CHECK_NEAR(stats::quantile(v, 1.0),  9.0,  1e-12);
    // Median of {1,1,2,3,4,5,6,9} = (3+4)/2 = 3.5
    CHECK_NEAR(stats::quantile(v, 0.5),  3.5,  1e-12);
}

static void test_statistics_quantile_single()
{
    // Single-element vector should return that element for any q
    const std::vector<double> v = {42.0};
    CHECK_NEAR(stats::quantile(v, 0.0),  42.0, 1e-12);
    CHECK_NEAR(stats::quantile(v, 0.5),  42.0, 1e-12);
    CHECK_NEAR(stats::quantile(v, 1.0),  42.0, 1e-12);
}

static void test_statistics_summarize()
{
    std::vector<double> v(1000);
    for (std::size_t i = 0; i < 1000; ++i) v[i] = static_cast<double>(i + 1);

    const auto s = stats::summarize(v);
    CHECK_NEAR(s.p50,   500.5, 1.0);   // median ≈ 500.5
    CHECK(s.p05 < s.p50);
    CHECK(s.p50 < s.p95);
    CHECK(s.std_ > 0.0);
}

static void test_statistics_empty_throws()
{
    const std::vector<double> empty;
    CHECK_THROWS(stats::mean(empty));
    CHECK_THROWS(stats::quantile(empty, 0.5));
    CHECK_THROWS(stats::summarize(empty));
}

static void test_statistics_normalCdf()
{
    CHECK_NEAR(stats::normalCdf(0.0),   0.5,    1e-10);
    CHECK_NEAR(stats::normalCdf(-1.96), 0.025,  1e-3);
    CHECK_NEAR(stats::normalCdf( 1.96), 0.975,  1e-3);
}

// ---------------------------------------------------------------------------
// interpolation module
// ---------------------------------------------------------------------------

static void test_interp_linear_exact()
{
    const std::vector<double> xs = {0.0, 1.0, 2.0, 3.0};
    const std::vector<double> ys = {0.0, 1.0, 4.0, 9.0};

    // Exact knot values
    for (std::size_t i = 0; i < xs.size(); ++i)
        CHECK_NEAR(interp::linear(xs, ys, xs[i]), ys[i], 1e-12);
}

static void test_interp_linear_midpoints()
{
    const std::vector<double> xs = {0.0, 2.0, 4.0};
    const std::vector<double> ys = {0.0, 2.0, 0.0};

    CHECK_NEAR(interp::linear(xs, ys, 1.0), 1.0, 1e-12);
    CHECK_NEAR(interp::linear(xs, ys, 3.0), 1.0, 1e-12);
}

static void test_interp_spline_linear_data()
{
    // A cubic spline through linear data must reproduce the line exactly
    const std::vector<double> xs = {0.0, 1.0, 2.0, 3.0, 4.0};
    std::vector<double> ys(5);
    for (int i = 0; i < 5; ++i) ys[i] = 2.0 * i + 1.0;   // y = 2x + 1

    const interp::CubicSpline sp(xs, ys);
    for (double x : {0.5, 1.5, 2.5, 3.5})
        CHECK_NEAR(sp.eval(x), 2.0 * x + 1.0, 1e-9);
}

static void test_interp_spline_quadratic()
{
    // Spline through y = x² should interpolate well
    const std::vector<double> xs = {0.0, 1.0, 2.0, 3.0, 4.0, 5.0};
    std::vector<double> ys(6);
    for (int i = 0; i < 6; ++i) ys[i] = static_cast<double>(i * i);

    const interp::CubicSpline sp(xs, ys);
    CHECK_NEAR(sp.eval(1.5), 1.5 * 1.5, 0.1);   // within 0.1 of true value
    CHECK_NEAR(sp.eval(2.5), 2.5 * 2.5, 0.1);
}

static void test_interp_invalid_throws()
{
    const std::vector<double> empty;
    CHECK_THROWS(interp::linear(empty, empty, 1.0));
    // Non-monotone x
    CHECK_THROWS(interp::CubicSpline({3.0, 1.0, 2.0}, {0.0, 1.0, 2.0}));
}

// ---------------------------------------------------------------------------
// glacier module
// ---------------------------------------------------------------------------

static glacier::GlacierParams makeTestGlacier()
{
    glacier::GlacierParams p;
    p.name                = "Test Glacier";
    p.region              = "Test Region";
    p.rgi_region          = 0;
    p.latitude_deg        = 46.0;
    p.longitude_deg       = 10.0;
    p.mean_elevation_m    = 2800.0;
    p.initial_area_km2    = 10.0;
    p.initial_volume_km3  = 1.0;
    p.melt_factor_mm_d_C  = 6.0;   // mm ice °C⁻¹ day⁻¹
    p.precip_annual_mm    = 1200.0;
    p.temp_baseline_C     = -5.0;
    p.accumulation_frac   = 0.80;
    return p;
}

static void test_glacier_no_melt_at_cold_baseline()
{
    // Very cold glacier: baseline -20 °C, no temperature anomaly → no melt
    glacier::GlacierParams p = makeTestGlacier();
    p.temp_baseline_C = -20.0;
    p.melt_factor_mm_d_C = 6.0;

    glacier::GlacierModel model(p);
    const double v0 = model.state().volume_km3;
    model.step(0.0, 0.0);
    // With T = -20 °C (+8 °C amplitude → max -12 °C), PDD ≈ 0
    // Volume should grow (accumulation > ablation)
    CHECK(model.state().volume_km3 >= v0);
}

static void test_glacier_volume_decreases_under_warming()
{
    glacier::GlacierParams p = makeTestGlacier();
    p.temp_baseline_C = -2.0;  // near-melting conditions

    glacier::GlacierModel model(p);
    const double v0 = model.state().volume_km3;
    // Apply +4 °C anomaly for 20 years
    for (int y = 0; y < 20; ++y)
        model.step(4.0, 0.0);

    CHECK(model.state().volume_km3 < v0);
}

static void test_glacier_fully_melted_stays_zero()
{
    glacier::GlacierParams p = makeTestGlacier();
    p.initial_volume_km3 = 0.001;  // tiny glacier
    p.temp_baseline_C    = 5.0;    // very warm

    glacier::GlacierModel model(p);
    // Run until melted
    for (int y = 0; y < 100; ++y)
        model.step(5.0, 0.0);

    CHECK(model.state().volume_km3 == 0.0);
    // Cumulative SLR must be positive and finite
    CHECK(model.state().cumulative_slr_mm > 0.0);
    CHECK(std::isfinite(model.state().cumulative_slr_mm));
}

static void test_glacier_slr_positive()
{
    glacier::GlacierParams p = makeTestGlacier();
    p.temp_baseline_C = 0.0;

    glacier::GlacierModel model(p);
    for (int y = 0; y < 50; ++y)
        model.step(3.0, 0.0);

    CHECK(model.state().cumulative_slr_mm > 0.0);
}

static void test_glacier_reset()
{
    glacier::GlacierParams p = makeTestGlacier();
    glacier::GlacierModel model(p);

    for (int y = 0; y < 10; ++y) model.step(2.0, 0.0);
    CHECK(model.state().cumulative_slr_mm > 0.0);

    model.reset();
    CHECK_NEAR(model.state().volume_km3,       p.initial_volume_km3, 1e-12);
    CHECK_NEAR(model.state().cumulative_slr_mm, 0.0,                 1e-12);
}

// ---------------------------------------------------------------------------
// climate module
// ---------------------------------------------------------------------------

static climate::ClimateScenario makeTestScenario(climate::Scenario s)
{
    std::vector<climate::ProjectionRecord> recs;
    climate::ProjectionRecord r;
    r.year = 2000;
    r.rcp26_mean = 0.8;  r.rcp26_p05 = 0.5;  r.rcp26_p95 = 1.1;
    r.rcp45_mean = 0.8;  r.rcp45_p05 = 0.5;  r.rcp45_p95 = 1.1;
    r.rcp85_mean = 0.8;  r.rcp85_p05 = 0.5;  r.rcp85_p95 = 1.1;
    r.precip_rcp26 = 0.0; r.precip_rcp45 = 0.0; r.precip_rcp85 = 0.0;
    recs.push_back(r);

    r.year = 2100;
    r.rcp26_mean = 1.3;  r.rcp26_p05 = 0.9;  r.rcp26_p95 = 1.7;
    r.rcp45_mean = 2.3;  r.rcp45_p05 = 1.5;  r.rcp45_p95 = 3.1;
    r.rcp85_mean = 4.8;  r.rcp85_p05 = 3.3;  r.rcp85_p95 = 6.3;
    r.precip_rcp26 = 0.01; r.precip_rcp45 = 0.04; r.precip_rcp85 = 0.10;
    recs.push_back(r);

    return climate::ClimateScenario(recs, s);
}

static void test_climate_interpolation()
{
    auto scen = makeTestScenario(climate::Scenario::RCP26);
    // At year 2000, temp anomaly = 0.8 °C
    CHECK_NEAR(scen.tempAnomaly(2000.0), 0.8, 1e-10);
    // At year 2100, temp anomaly = 1.3 °C
    CHECK_NEAR(scen.tempAnomaly(2100.0), 1.3, 1e-10);
    // At year 2050, temp anomaly should be interpolated between 0.8 and 1.3
    const double mid = scen.tempAnomaly(2050.0);
    CHECK(mid > 0.8 && mid < 1.3);
}

static void test_climate_rcp85_warmer_than_rcp26()
{
    auto s26 = makeTestScenario(climate::Scenario::RCP26);
    auto s85 = makeTestScenario(climate::Scenario::RCP85);
    for (int y : {2030, 2050, 2100})
        CHECK(s85.tempAnomaly(y) > s26.tempAnomaly(y));
}

static void test_climate_precip_change()
{
    auto scen = makeTestScenario(climate::Scenario::RCP85);
    // In makeTestScenario: precip_rcp85 = 0.0 at 2000, 0.10 at 2100
    CHECK_NEAR(scen.precipChange(2000.0), 0.00, 1e-10);
    CHECK_NEAR(scen.precipChange(2100.0), 0.10, 1e-10);
    // Mid-point should be interpolated
    const double mid = scen.precipChange(2050.0);
    CHECK(mid > 0.0 && mid < 0.10);
}

static void test_climate_stddev_positive()
{
    auto scen = makeTestScenario(climate::Scenario::RCP45);
    const double sigma = scen.tempStdDev(2050.0);
    CHECK(sigma > 0.0);
    CHECK(std::isfinite(sigma));
}

static void test_climate_scenario_labels()
{
    CHECK(std::string(climate::scenarioLabel(climate::Scenario::RCP26)) == "RCP2.6");
    CHECK(std::string(climate::scenarioLabel(climate::Scenario::RCP45)) == "RCP4.5");
    CHECK(std::string(climate::scenarioLabel(climate::Scenario::RCP85)) == "RCP8.5");
}

// ---------------------------------------------------------------------------
// End-to-end smoke test
// ---------------------------------------------------------------------------

static void test_simulation_smoke()
{
    // Run a very small simulation (10 runs, 5 years) to verify the pipeline
    montecarlo::SimConfig cfg;
    cfg.start_year    = 2000;
    cfg.end_year      = 2005;
    cfg.n_runs        = 10;
    cfg.seed          = 99;
    cfg.scenarios     = {climate::Scenario::RCP45};
    cfg.glacier_data_path  = "data/glacier_inventory.csv";
    cfg.climate_data_path  = "data/climate_projections.csv";
    cfg.output_dir         = "/tmp/glacier_test_results";

    const auto results = montecarlo::run(cfg);
    CHECK(results.size() == 1);
    CHECK(results[0].scenario == climate::Scenario::RCP45);
    CHECK(results[0].annual.size() == 6);  // 2000..2005 inclusive

    // Sea level in 2005 should be non-negative and finite
    const auto& last = results[0].annual.back();
    CHECK(last.year == 2005);
    CHECK(last.stats.p50 >= 0.0);
    CHECK(std::isfinite(last.stats.p50));
    CHECK(last.stats.p05 <= last.stats.p50);
    CHECK(last.stats.p50 <= last.stats.p95);
}

// ---------------------------------------------------------------------------
// main
// ---------------------------------------------------------------------------

int main()
{
    std::cout << "Running unit tests…\n";

    test_constants();
    test_statistics_mean();
    test_statistics_stddev();
    test_statistics_quantile();
    test_statistics_quantile_single();
    test_statistics_summarize();
    test_statistics_empty_throws();
    test_statistics_normalCdf();

    test_interp_linear_exact();
    test_interp_linear_midpoints();
    test_interp_spline_linear_data();
    test_interp_spline_quadratic();
    test_interp_invalid_throws();

    test_glacier_no_melt_at_cold_baseline();
    test_glacier_volume_decreases_under_warming();
    test_glacier_fully_melted_stays_zero();
    test_glacier_slr_positive();
    test_glacier_reset();

    test_climate_interpolation();
    test_climate_rcp85_warmer_than_rcp26();
    test_climate_precip_change();
    test_climate_stddev_positive();
    test_climate_scenario_labels();

    test_simulation_smoke();

    std::cout << "\n"
              << "Results: " << g_pass << " passed, " << g_fail << " failed.\n";

    return g_fail > 0 ? EXIT_FAILURE : EXIT_SUCCESS;
}
