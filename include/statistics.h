#pragma once

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

namespace stats {

// ---------------------------------------------------------------------------
// Basic descriptive statistics
// ---------------------------------------------------------------------------

/** Arithmetic mean of a sample. */
double mean(const std::vector<double>& v);

/** Population standard deviation (divides by N). */
double stddev(const std::vector<double>& v);

/** Sample standard deviation (divides by N-1). */
double sampleStddev(const std::vector<double>& v);

/** Minimum value of a sample. */
double min(const std::vector<double>& v);

/** Maximum value of a sample. */
double max(const std::vector<double>& v);

/**
 * Quantile (percentile) of a sorted or unsorted sample.
 *
 * Uses linear interpolation between adjacent order statistics
 * (equivalent to numpy's percentile with interpolation='linear').
 *
 * @param v     Sample values (need not be sorted; a copy is sorted internally).
 * @param q     Quantile in [0, 1].
 * @throws std::invalid_argument if q is outside [0, 1] or v is empty.
 */
double quantile(std::vector<double> v, double q);

/**
 * Compute multiple quantiles in a single pass over the sorted data.
 *
 * @param v  Sample values.
 * @param qs Vector of quantiles, each in [0, 1].
 * @return   Vector of quantile values in the same order as qs.
 */
std::vector<double> quantiles(std::vector<double> v,
                              const std::vector<double>& qs);

// ---------------------------------------------------------------------------
// Distribution helpers
// ---------------------------------------------------------------------------

/**
 * Evaluate the standard normal CDF Φ(x).
 * Uses the complementary error function from <cmath>.
 */
double normalCdf(double x);

/**
 * Evaluate the standard normal quantile function Φ⁻¹(p).
 * Approximation accurate to ~1e-9 over p ∈ (1e-10, 1-1e-10).
 *
 * Reference: Abramowitz & Stegun 26.2.23 with Horner refinement.
 */
double normalQuantile(double p);

// ---------------------------------------------------------------------------
// Summary record produced for each simulation output series
// ---------------------------------------------------------------------------

struct SummaryStats {
    double p05;     ///< 5th  percentile
    double p25;     ///< 25th percentile
    double p50;     ///< Median
    double mean_;   ///< Arithmetic mean
    double p75;     ///< 75th percentile
    double p95;     ///< 95th percentile
    double std_;    ///< Sample standard deviation
};

/**
 * Compute SummaryStats for a sample vector.
 * @throws std::invalid_argument if v is empty.
 */
SummaryStats summarize(std::vector<double> v);

// ---------------------------------------------------------------------------
// Bootstrap confidence interval
// ---------------------------------------------------------------------------

/**
 * Non-parametric bootstrap confidence interval for a summary statistic.
 *
 * @param v          Original sample.
 * @param statFn     Function computing the statistic of interest (e.g. mean).
 * @param n_boot     Number of bootstrap replicates (default 2000).
 * @param alpha      Significance level; CI covers (1-alpha) probability (default 0.05).
 * @param seed       RNG seed for reproducibility (default 42).
 * @return           Pair { lower, upper } confidence bounds.
 */
std::pair<double, double>
bootstrapCI(const std::vector<double>& v,
            double (*statFn)(const std::vector<double>&),
            unsigned int n_boot = 2000,
            double alpha = 0.05,
            unsigned int seed = 42);

} // namespace stats
