#pragma once

#include <stdexcept>
#include <vector>

namespace interp {

/**
 * Piecewise-linear (first-order) interpolation.
 *
 * Given two parallel vectors of x and y values (x must be strictly
 * monotonically increasing), returns the linearly interpolated y value
 * at position xq.
 *
 * Extrapolation is performed using the slope of the nearest end segment.
 *
 * @throws std::invalid_argument if xs and ys differ in size or are empty.
 */
double linear(const std::vector<double>& xs,
              const std::vector<double>& ys,
              double xq);

/**
 * Evaluate piecewise-linear interpolation for a vector of query points.
 * Each element of xqs is interpolated independently.
 *
 * @throws std::invalid_argument if xs and ys differ in size or are empty.
 */
std::vector<double> linearBatch(const std::vector<double>& xs,
                                const std::vector<double>& ys,
                                const std::vector<double>& xqs);

// ---------------------------------------------------------------------------
// Natural cubic spline
// ---------------------------------------------------------------------------

/**
 * Natural cubic spline interpolant.
 *
 * Constructed from n control points (xs, ys) with xs strictly increasing.
 * Evaluating the spline at a query point xq returns a smooth C² interpolant.
 * Extrapolation falls back to linear extension of the terminal segment.
 *
 * Reference: de Boor, C. (1978) – A Practical Guide to Splines.
 */
class CubicSpline {
public:
    /**
     * Construct a natural (not-a-knot) cubic spline from control points.
     *
     * @throws std::invalid_argument if xs is not strictly increasing or
     *         if xs and ys differ in size or have fewer than 2 points.
     */
    CubicSpline(const std::vector<double>& xs, const std::vector<double>& ys);

    /**
     * Evaluate the spline at a single query point.
     */
    double eval(double xq) const;

    /**
     * Evaluate the spline's first derivative at a query point.
     */
    double derivative(double xq) const;

private:
    std::vector<double> xs_;   ///< Knot x-values
    std::vector<double> a_;    ///< Polynomial coefficients: value at knot
    std::vector<double> b_;    ///< First derivative coefficients
    std::vector<double> c_;    ///< Second derivative / 2
    std::vector<double> d_;    ///< Third derivative / 6

    /// Find the index i such that xs_[i] <= xq < xs_[i+1].
    std::size_t findSegment(double xq) const;
};

} // namespace interp
