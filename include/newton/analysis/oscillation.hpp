#pragma once
// newton/analysis/oscillation.hpp — measurements on an oscillating trajectory.
//
// All functions measure the x-component r.x (the 1D oscillator convention; r.y and r.z are
// ignored) to compare a simulate()'d Trajectory with analytic::SHM / DampedOscillator /
// DrivenOscillator.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include <newton/core/trajectory.hpp>

namespace newton::analysis {

/// Times and r.x values of the local maxima found in a Trajectory, in time order; peaks.t[i] and
/// peaks.x[i] describe the same peak. Used for log-decrement extraction from a damped
/// oscillator's envelope (successive peak heights shrink by a constant ratio).
struct PeakList {
    std::vector<double> t;  ///< times of the peaks [s]
    std::vector<double> x;  ///< r.x at each peak [m]
};

/// Local maxima of r.x by 3-point comparison: sample i is a peak iff x[i-1] < x[i] > x[i+1].
/// Can miss a peak on a two-sample plateau or between grid points, so measure_period() uses
/// interpolated zero crossings instead for anything precision-sensitive.
[[nodiscard]] inline PeakList find_peaks(const Trajectory& traj) {
    PeakList peaks;
    for (std::size_t i = 1; i + 1 < traj.size(); ++i) {
        const double x_prev = traj.states[i - 1].r.x;
        const double x_cur  = traj.states[i].r.x;
        const double x_next = traj.states[i + 1].r.x;
        if (x_cur > x_prev && x_cur > x_next) {
            peaks.t.push_back(traj.states[i].t);
            peaks.x.push_back(x_cur);
        }
    }
    return peaks;
}

/// Period estimated from the mean spacing of upward zero crossings of r.x (a sample pair where x
/// goes from negative to non-negative). Each crossing time is linearly interpolated within its
/// pair. Returns 0.0 if fewer than two crossings are found.
///
/// For x(t) oscillating about 0 (SHM and its damped/driven relatives), consecutive upward
/// crossings are one period apart; averaging over many also averages out interpolation error.
[[nodiscard]] inline double measure_period(const Trajectory& traj) {
    std::vector<double> crossings;
    for (std::size_t i = 1; i < traj.size(); ++i) {
        const double x0 = traj.states[i - 1].r.x;
        const double x1 = traj.states[i].r.x;
        if (x0 < 0.0 && x1 >= 0.0) {
            const double t0 = traj.states[i - 1].t;
            const double t1 = traj.states[i].t;
            // Root of the line through (t0,x0)-(t1,x1); x1 - x0 > 0 here, so no division by zero.
            crossings.push_back(t0 + (-x0) / (x1 - x0) * (t1 - t0));
        }
    }
    if (crossings.size() < 2) return 0.0;
    // Mean spacing = (last - first) / (count - 1).
    return (crossings.back() - crossings.front()) /
           static_cast<double>(crossings.size() - 1);
}

/// Steady-state amplitude: max |r.x| over samples with t >= t_start. Pick t_start several damping
/// times (roughly 5/beta) after the drive turns on so the transient has decayed.
/// @param traj    trajectory to measure
/// @param t_start earliest time [s] to include in the max
[[nodiscard]] inline double measure_amplitude(const Trajectory& traj, double t_start) {
    double amplitude = 0.0;
    for (const auto& s : traj.states) {
        if (s.t >= t_start) amplitude = std::max(amplitude, std::fabs(s.r.x));
    }
    return amplitude;
}

}  // namespace newton::analysis
