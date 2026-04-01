#include "interpolation.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace interp {

// ---------------------------------------------------------------------------
// Piecewise-linear interpolation
// ---------------------------------------------------------------------------

double linear(const std::vector<double>& xs,
              const std::vector<double>& ys,
              double xq)
{
    if (xs.size() != ys.size() || xs.empty())
        throw std::invalid_argument(
            "interp::linear – xs and ys must be non-empty and the same size");

    const std::size_t n = xs.size();

    // Clamp / extrapolate at the left boundary
    if (xq <= xs.front()) {
        if (n < 2) return ys.front();
        const double slope = (ys[1] - ys[0]) / (xs[1] - xs[0]);
        return ys.front() + slope * (xq - xs.front());
    }

    // Clamp / extrapolate at the right boundary
    if (xq >= xs.back()) {
        if (n < 2) return ys.back();
        const double slope = (ys[n-1] - ys[n-2]) / (xs[n-1] - xs[n-2]);
        return ys.back() + slope * (xq - xs.back());
    }

    // Binary search for bracketing interval
    auto it = std::lower_bound(xs.begin(), xs.end(), xq);
    const std::size_t hi = static_cast<std::size_t>(it - xs.begin());
    const std::size_t lo = hi - 1;

    const double t = (xq - xs[lo]) / (xs[hi] - xs[lo]);
    return ys[lo] + t * (ys[hi] - ys[lo]);
}

std::vector<double> linearBatch(const std::vector<double>& xs,
                                const std::vector<double>& ys,
                                const std::vector<double>& xqs)
{
    std::vector<double> result;
    result.reserve(xqs.size());
    for (double xq : xqs)
        result.push_back(linear(xs, ys, xq));
    return result;
}

// ---------------------------------------------------------------------------
// Natural cubic spline
// ---------------------------------------------------------------------------

CubicSpline::CubicSpline(const std::vector<double>& xs,
                         const std::vector<double>& ys)
    : xs_(xs)
{
    const std::size_t n = xs.size();
    if (n != ys.size() || n < 2)
        throw std::invalid_argument(
            "CubicSpline: need at least 2 points with matching x and y sizes");

    for (std::size_t i = 1; i < n; ++i)
        if (xs[i] <= xs[i-1])
            throw std::invalid_argument(
                "CubicSpline: x values must be strictly increasing");

    // Set up the tridiagonal system for the second derivatives (M_i = 2*c_i)
    // using the natural spline boundary conditions: M_0 = M_{n-1} = 0.
    const std::size_t m = n - 1;  // number of segments

    a_ = ys;  // spline values at knots

    // Interval widths
    std::vector<double> h(m);
    for (std::size_t i = 0; i < m; ++i)
        h[i] = xs[i+1] - xs[i];

    // Right-hand side of the tridiagonal system
    std::vector<double> rhs(n, 0.0);
    for (std::size_t i = 1; i < m; ++i)
        rhs[i] = 3.0 * ((ys[i+1] - ys[i]) / h[i] - (ys[i] - ys[i-1]) / h[i-1]);

    // Thomas algorithm (LU decomposition of symmetric tridiagonal)
    std::vector<double> diag(n, 2.0);
    std::vector<double> upper(n, 0.0);
    for (std::size_t i = 1; i < m; ++i) {
        diag[i]  = 2.0 * (h[i-1] + h[i]);
        upper[i] = h[i];
    }
    // Natural BC: diag[0] = diag[n-1] = 1, rhs[0] = rhs[n-1] = 0
    diag[0]   = 1.0;
    diag[n-1] = 1.0;

    // Forward elimination
    std::vector<double> c_coef(n, 0.0);   // second derivatives / 2
    std::vector<double> d_vec = rhs;
    std::vector<double> diag_fwd = diag;
    std::vector<double> upper_fwd = upper;

    for (std::size_t i = 1; i < n; ++i) {
        if (i < m) {
            const double w = h[i-1] / diag_fwd[i-1];
            diag_fwd[i] -= w * upper_fwd[i-1];
            d_vec[i]    -= w * d_vec[i-1];
        }
    }

    // Back substitution
    c_coef[n-1] = d_vec[n-1] / diag_fwd[n-1];
    for (int i = static_cast<int>(n) - 2; i >= 0; --i) {
        const std::size_t ui = static_cast<std::size_t>(i);
        c_coef[ui] = (d_vec[ui]
                      - (ui < m ? upper_fwd[ui] * c_coef[ui+1] : 0.0))
                     / diag_fwd[ui];
    }

    // Derive b and d coefficients for each segment
    b_.resize(m);
    c_.resize(m);
    d_.resize(m);

    for (std::size_t i = 0; i < m; ++i) {
        c_[i] = c_coef[i];
        d_[i] = (c_coef[i+1] - c_coef[i]) / (3.0 * h[i]);
        b_[i] = (ys[i+1] - ys[i]) / h[i]
                - h[i] * (2.0 * c_coef[i] + c_coef[i+1]) / 3.0;
    }
}

std::size_t CubicSpline::findSegment(double xq) const
{
    // Binary search returning index of the left knot
    const auto it = std::lower_bound(xs_.begin(), xs_.end(), xq);
    std::size_t idx = static_cast<std::size_t>(it - xs_.begin());
    if (idx == 0) return 0;
    if (idx >= xs_.size() - 1) return xs_.size() - 2;
    return idx - 1;
}

double CubicSpline::eval(double xq) const
{
    // Extrapolate linearly outside the data range
    if (xq < xs_.front()) {
        const double dx = xq - xs_.front();
        return a_.front() + b_.front() * dx;
    }
    if (xq > xs_.back()) {
        const std::size_t last = xs_.size() - 2;
        const double dx = xq - xs_[last];
        return a_[last] + b_[last] * dx
               + c_[last] * dx * dx
               + d_[last] * dx * dx * dx;
    }

    const std::size_t i = findSegment(xq);
    const double dx = xq - xs_[i];
    return a_[i]
           + b_[i] * dx
           + c_[i] * dx * dx
           + d_[i] * dx * dx * dx;
}

double CubicSpline::derivative(double xq) const
{
    if (xq < xs_.front())
        return b_.front();
    if (xq > xs_.back()) {
        const std::size_t last = xs_.size() - 2;
        const double dx = xq - xs_[last];
        return b_[last] + 2.0 * c_[last] * dx + 3.0 * d_[last] * dx * dx;
    }

    const std::size_t i = findSegment(xq);
    const double dx = xq - xs_[i];
    return b_[i] + 2.0 * c_[i] * dx + 3.0 * d_[i] * dx * dx;
}

} // namespace interp
