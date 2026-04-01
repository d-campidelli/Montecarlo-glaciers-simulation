#include "statistics.h"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <random>
#include <stdexcept>

namespace stats {

// ---------------------------------------------------------------------------
// Basic descriptive statistics
// ---------------------------------------------------------------------------

double mean(const std::vector<double>& v)
{
    if (v.empty())
        throw std::invalid_argument("stats::mean – empty input vector");
    return std::accumulate(v.begin(), v.end(), 0.0) / static_cast<double>(v.size());
}

double stddev(const std::vector<double>& v)
{
    if (v.empty())
        throw std::invalid_argument("stats::stddev – empty input vector");
    const double mu = mean(v);
    double sum = 0.0;
    for (double x : v) {
        const double d = x - mu;
        sum += d * d;
    }
    return std::sqrt(sum / static_cast<double>(v.size()));
}

double sampleStddev(const std::vector<double>& v)
{
    if (v.size() < 2)
        throw std::invalid_argument("stats::sampleStddev – need at least 2 elements");
    const double mu = mean(v);
    double sum = 0.0;
    for (double x : v) {
        const double d = x - mu;
        sum += d * d;
    }
    return std::sqrt(sum / static_cast<double>(v.size() - 1));
}

double min(const std::vector<double>& v)
{
    if (v.empty())
        throw std::invalid_argument("stats::min – empty input vector");
    return *std::min_element(v.begin(), v.end());
}

double max(const std::vector<double>& v)
{
    if (v.empty())
        throw std::invalid_argument("stats::max – empty input vector");
    return *std::max_element(v.begin(), v.end());
}

// ---------------------------------------------------------------------------
// Quantile (linear interpolation method)
// ---------------------------------------------------------------------------

double quantile(std::vector<double> v, double q)
{
    if (v.empty())
        throw std::invalid_argument("stats::quantile – empty input vector");
    if (q < 0.0 || q > 1.0)
        throw std::invalid_argument("stats::quantile – q must be in [0, 1]");

    std::sort(v.begin(), v.end());
    const std::size_t n = v.size();

    if (n == 1) return v[0];

    // Map quantile q to a fractional index in [0, n-1]
    const double idx = q * static_cast<double>(n - 1);
    const std::size_t lo = static_cast<std::size_t>(idx);
    const std::size_t hi = lo + 1;
    const double frac = idx - static_cast<double>(lo);

    if (hi >= n) return v[n - 1];
    return v[lo] + frac * (v[hi] - v[lo]);
}

std::vector<double> quantiles(std::vector<double> v,
                              const std::vector<double>& qs)
{
    if (v.empty())
        throw std::invalid_argument("stats::quantiles – empty input vector");

    std::sort(v.begin(), v.end());
    const std::size_t n = v.size();

    std::vector<double> result;
    result.reserve(qs.size());

    for (double q : qs) {
        if (q < 0.0 || q > 1.0)
            throw std::invalid_argument("stats::quantiles – each q must be in [0, 1]");
        if (n == 1) { result.push_back(v[0]); continue; }

        const double idx  = q * static_cast<double>(n - 1);
        const std::size_t lo = static_cast<std::size_t>(idx);
        const std::size_t hi = lo + 1;
        const double frac = idx - static_cast<double>(lo);

        if (hi >= n) result.push_back(v[n - 1]);
        else         result.push_back(v[lo] + frac * (v[hi] - v[lo]));
    }
    return result;
}

// ---------------------------------------------------------------------------
// Normal distribution helpers
// ---------------------------------------------------------------------------

double normalCdf(double x)
{
    return 0.5 * std::erfc(-x * M_SQRT1_2);
}

// Rational approximation for the normal quantile (Abramowitz & Stegun 26.2.23)
double normalQuantile(double p)
{
    if (p <= 0.0 || p >= 1.0)
        throw std::invalid_argument("normalQuantile: p must be in (0, 1)");

    // Use symmetry: handle p > 0.5 via -normalQuantile(1-p)
    const bool upper = (p > 0.5);
    const double q = upper ? 1.0 - p : p;

    const double t = std::sqrt(-2.0 * std::log(q));

    // Coefficients from Abramowitz & Stegun 26.2.23
    static constexpr double c0 = 2.515517;
    static constexpr double c1 = 0.802853;
    static constexpr double c2 = 0.010328;
    static constexpr double d1 = 1.432788;
    static constexpr double d2 = 0.189269;
    static constexpr double d3 = 0.001308;

    const double x = t - (c0 + c1*t + c2*t*t)
                          / (1.0 + d1*t + d2*t*t + d3*t*t*t);

    return upper ? x : -x;
}

// ---------------------------------------------------------------------------
// SummaryStats
// ---------------------------------------------------------------------------

SummaryStats summarize(std::vector<double> v)
{
    if (v.empty())
        throw std::invalid_argument("stats::summarize – empty input vector");

    SummaryStats s;
    s.mean_ = mean(v);
    s.std_  = v.size() > 1 ? sampleStddev(v) : 0.0;

    auto qs = quantiles(v, {0.05, 0.25, 0.50, 0.75, 0.95});
    s.p05 = qs[0];
    s.p25 = qs[1];
    s.p50 = qs[2];
    s.p75 = qs[3];
    s.p95 = qs[4];
    return s;
}

// ---------------------------------------------------------------------------
// Bootstrap confidence interval
// ---------------------------------------------------------------------------

std::pair<double, double>
bootstrapCI(const std::vector<double>& v,
            double (*statFn)(const std::vector<double>&),
            unsigned int n_boot,
            double alpha,
            unsigned int seed)
{
    if (v.empty())
        throw std::invalid_argument("bootstrapCI: empty sample");

    std::mt19937 rng(seed);
    std::uniform_int_distribution<std::size_t> idx_dist(0, v.size() - 1);

    std::vector<double> boot_stats;
    boot_stats.reserve(n_boot);

    std::vector<double> sample(v.size());
    for (unsigned int b = 0; b < n_boot; ++b) {
        for (std::size_t i = 0; i < v.size(); ++i)
            sample[i] = v[idx_dist(rng)];
        boot_stats.push_back(statFn(sample));
    }

    const double lo = quantile(boot_stats, alpha / 2.0);
    const double hi = quantile(boot_stats, 1.0 - alpha / 2.0);
    return {lo, hi};
}

} // namespace stats
