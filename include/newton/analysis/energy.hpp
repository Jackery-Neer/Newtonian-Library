#pragma once
// newton/analysis/energy.hpp — energy diagnostics for a simulated trajectory.
//
// For a static potential and no other forces, energy_drift() measures
// numerical error. With drag, drives or a moving potential, energy_balance()
// accounts for work and explicit time dependence before measuring the error.
//
// A potential is a callable double U(const Vec3& r) or, if time-dependent,
// double U(double t, const Vec3& r).

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <type_traits>
#include <vector>

#include <newton/core/particle.hpp>
#include <newton/core/trajectory.hpp>
#include <newton/core/vec3.hpp>

namespace newton::analysis {

/// Kinetic energy T = 1/2 m |v|^2.
/// @param mass particle mass [kg]
/// @param v    velocity [m/s]
[[nodiscard]] inline double kinetic_energy(double mass, const Vec3& v) {
    return 0.5 * mass * norm2(v);
}

namespace detail {

/// True when U can be called as U(t, r): a time-dependent potential U(r, t).
template <class PotentialFn>
inline constexpr bool is_time_dependent_potential_v =
    std::is_invocable_v<PotentialFn&, double, const Vec3&>;

/// U evaluated at one instant, preferring U(t, r) when U accepts it.
template <class PotentialFn>
[[nodiscard]] double potential_at(PotentialFn& U, double t, const Vec3& r) {
    if constexpr (is_time_dependent_potential_v<PotentialFn>) {
        return U(t, r);
    } else {
        (void)t;  // a static potential ignores the time
        return U(r);
    }
}

/// A time step for a centred finite-difference stencil. Start with a small fraction of the
/// locally recorded time gap, then round up to a multiple of the floating-point spacing at t,
/// so t +/- d and t +/- 2d stay distinct representable times without letting an absolute
/// timestamp turn a millisecond-scale stencil into a huge one.
[[nodiscard]] inline double time_derivative_step(double t, double local_gap) {
    const double desired = 1e-2 * local_gap;
    const double forward_ulp = std::nextafter(t, std::numeric_limits<double>::infinity()) - t;
    const double backward_ulp = t - std::nextafter(t, -std::numeric_limits<double>::infinity());
    const double ulp = std::max(forward_ulp, backward_ulp);

    // A finite timestamp has a positive neighbouring spacing; fall back to the gap-based
    // choice for malformed input rather than produce a NaN derivative.
    if (!(ulp > 0.0) || !std::isfinite(ulp)) return desired;

    // Snap to the coarser neighbouring spacing: at a power-of-two boundary the spacing just
    // below t is half that just above it, and this keeps the negative offsets exact.
    const double multiples = std::ceil(std::max(desired, ulp) / ulp);
    if (!std::isfinite(multiples)) return desired;
    return multiples * ulp;
}

/// Cumulative integral of samples f_i taken at times t_i (strictly increasing, not necessarily
/// evenly spaced): out[0] = 0 and out[i] = integral of f from t_0 to t_i. Used for work
/// (f = power) and for the dU/dt term of the energy ledger.
///
/// Composite Simpson on pairs of intervals, non-uniform:
///   - Even i: out[i] = out[i-2] + Simpson over samples (i-2, i-1, i):
///       H/6 [ (2 - h2/h1) f0 + H^2/(h1 h2) f1 + (2 - h1/h2) f2 ],
///       h1 = t1 - t0, h2 = t2 - t1, H = h1 + h2   (equal gaps: h/3 [1 4 1]).
///   - Odd i >= 3: out[i] = out[i-1] + the last interval integrated under the parabola through
///     samples (i-2, i-1, i): trapezoid minus a curvature term, h2 (f1 + f2)/2 - C h2^3 / 6,
///     C = the parabola's second divided difference.
///   - i == 1: the same, using the parabola through samples 0, 1, 2.
///   - Two samples only: the trapezoid. One: out = {0}.
/// Accuracy O(h^4) like Simpson's rule. A zero or negative gap (duplicated time stamp) cannot be
/// fitted by a parabola, so that piece falls back to the trapezoid.
[[nodiscard]] inline std::vector<double> cumulative_integral(const std::vector<double>& t,
                                                             const std::vector<double>& f) {
    const std::size_t n = t.size();
    std::vector<double> out(n, 0.0);
    if (n < 2) return out;

    auto trapezoid = [&](std::size_t a, std::size_t b) {
        return 0.5 * (t[b] - t[a]) * (f[a] + f[b]);
    };
    if (n == 2) {
        out[1] = trapezoid(0, 1);
        return out;
    }

    // Integral of the parabola through samples a, b, c (a < b < c) over the last interval
    // (b -> c), or over the first interval (a -> b) when `first` is set: trapezoid - C h^3 / 6.
    auto one_interval = [&](std::size_t a, std::size_t b, std::size_t c, bool first) {
        const double h1 = t[b] - t[a];
        const double h2 = t[c] - t[b];
        const std::size_t lo = first ? a : b;
        const std::size_t hi = first ? b : c;
        if (!(h1 > 0.0) || !(h2 > 0.0)) return trapezoid(lo, hi);
        const double C = (h1 * (f[c] - f[b]) - h2 * (f[b] - f[a])) / (h1 * h2 * (h1 + h2));
        const double h = t[hi] - t[lo];
        return trapezoid(lo, hi) - C * h * h * h / 6.0;
    };

    for (std::size_t i = 1; i < n; ++i) {
        if (i == 1) {
            out[1] = one_interval(0, 1, 2, /*first=*/true);
        } else if (i % 2 == 0) {
            const double h1 = t[i - 1] - t[i - 2];
            const double h2 = t[i] - t[i - 1];
            if (!(h1 > 0.0) || !(h2 > 0.0)) {
                out[i] = out[i - 1] + trapezoid(i - 1, i);
            } else if (h2 < 1e-3 * h1) {
                // Lopsided pair (simulate_until lands an event just past a step boundary): the
                // Simpson weights are ~h1/h2 and cancel catastrophically. Use the parabola
                // through the last three samples instead, which is well conditioned.
                out[i] = out[i - 1] + one_interval(i - 2, i - 1, i, /*first=*/false);
            } else {
                const double H = h1 + h2;
                out[i] = out[i - 2] + H / 6.0 *
                    ((2.0 - h2 / h1) * f[i - 2] + H * H / (h1 * h2) * f[i - 1] +
                     (2.0 - h1 / h2) * f[i]);
            }
        } else {
            out[i] = out[i - 1] + one_interval(i - 2, i - 1, i, /*first=*/false);
        }
    }
    return out;
}

}  // namespace detail

/// Total mechanical energy E = T + U at one instant.
///
/// With a time-dependent potential U(r, t), E is not constant even without dissipation:
/// dE/dt = dU/dt|_r, the power supplied by whoever moves the potential. E(t) also depends on the
/// additive gauge function c(t) in U; only differences via E(t) - E(0) = integral of dU/dt are
/// gauge-free.
///
/// U is called as U(s.t, s.r) when it accepts (double, Vec3), otherwise as U(s.r).
/// @param mass particle mass [kg]
/// @param s    state (r, v, t) to evaluate
/// @param U    potential energy: double U(const Vec3& r) [J] or
///             double U(double t, const Vec3& r) [J], t in [s], r in [m]
template <class PotentialFn>
[[nodiscard]] double total_energy(double mass, const State& s, PotentialFn&& U) {
    return kinetic_energy(mass, s.v) + detail::potential_at(U, s.t, s.r);
}

/// Relative energy drift over a trajectory: (E(t) - E(0)) / |E(0)|, one entry per sample in
/// traj.states, same length and order.
///
/// When E(0) is zero the scale is 1 J. Use energy_balance() when external
/// work or an explicitly time-dependent potential changes the energy.
/// @param traj trajectory to diagnose; traj.mass is used as the particle mass
/// @param U    potential energy: double U(const Vec3& r) [J] or
///             double U(double t, const Vec3& r) [J]
template <class PotentialFn>
[[nodiscard]] std::vector<double> energy_drift(const Trajectory& traj, PotentialFn&& U) {
    std::vector<double> drift;
    drift.reserve(traj.size());
    if (traj.empty()) return drift;

    const double E0 = total_energy(traj.mass, traj.states.front(), U);
    // E0 == 0 is legitimate (e.g. U zeroed at the release point); fall back to a scale of 1 J
    // rather than divide by zero.
    const double scale = (std::fabs(E0) > 0.0) ? std::fabs(E0) : 1.0;

    for (const State& s : traj.states) {
        drift.push_back((total_energy(traj.mass, s, U) - E0) / scale);
    }
    return drift;
}

/// Instantaneous power P = F . v delivered by a force to the particle [W].
///
/// dT/dt = F_net . v, and the same dot product for one force alone is its rate of doing work.
/// A force perpendicular to v does no work. Linear drag gives P = -b |v|².
/// @param F force: Vec3 F(double t, const Vec3& r, const Vec3& v) [N]
/// @param s state (t [s], r [m], v [m/s]) at which to evaluate it
template <class Force>
[[nodiscard]] double power(Force&& F, const State& s) {
    return dot(F(s.t, s.r, s.v), s.v);
}

/// Cumulative work W[i] = integral from t_0 to t_i of F . v dt, one entry per sample, aligned
/// with traj.states (W[0] = 0) [J].
///
/// Unlike fields::line_integral this follows the recorded trajectory in time, so it works for
/// velocity- and time-dependent forces. For the net force it reproduces the work-KE theorem,
/// W = ΔT. Drag in a stationary fluid gives W <= 0.
///
/// Power is evaluated at each sample and integrated with a non-uniform composite Simpson rule
/// (detail::cumulative_integral), so uneven spacing is fine. Accuracy is
/// O((record_every * dt)^4) plus the integrator's own error: for bookkeeping record every step
/// and resolve about 20 or more samples per oscillation period. 0 samples gives an empty result,
/// 1 gives {0}, 2 gives the trapezoid.
/// @param traj trajectory (positions [m], velocities [m/s], times [s])
/// @param F    force: Vec3 F(double t, const Vec3& r, const Vec3& v) [N]
template <class Force>
[[nodiscard]] std::vector<double> work_done(const Trajectory& traj, Force&& F) {
    std::vector<double> t;
    std::vector<double> P;
    t.reserve(traj.size());
    P.reserve(traj.size());
    for (const State& s : traj.states) {
        t.push_back(s.t);
        P.push_back(power(F, s));
    }
    return detail::cumulative_integral(t, P);
}

/// For F = -∇U + F_nc, the energy change is W_nc + ∫(∂U/∂t) dt.
/// Return the difference between measured and predicted energy changes at
/// each sample, divided by the largest T, |U - U₀|, |W_nc| or |∫(∂U/∂t) dt|
/// over the run (1 J if all vanish). A large residual can indicate a missing
/// force, a mismatched potential or insufficient time resolution.
///
/// For U(t, r), a five-point difference at fixed r estimates ∂U/∂t, including
/// samples just outside the time window at the endpoints. Record every step
/// to reduce quadrature error in work and the time integral.
///
/// @param traj trajectory; traj.mass is the particle mass [kg]
/// @param U    potential energy: double U(const Vec3& r) or
///             double U(double t, const Vec3& r) [J]
/// @param F_nc the non-conservative part: Vec3 F(double t, const Vec3& r,
///             const Vec3& v) [N]; pass a zero force when there is none
template <class PotentialFn, class Force>
[[nodiscard]] std::vector<double> energy_balance(const Trajectory& traj, PotentialFn&& U,
                                                 Force&& F_nc) {
    std::vector<double> residual;
    if (traj.empty()) return residual;
    const std::size_t n = traj.size();
    residual.reserve(n);

    const std::vector<double> W = work_done(traj, F_nc);

    // Cumulative integral of dU/dt along the path (zeros for a static U).
    std::vector<double> dUdt_int(n, 0.0);
    if constexpr (detail::is_time_dependent_potential_v<PotentialFn>) {
        std::vector<double> t(n);
        std::vector<double> dUdt(n);
        for (std::size_t i = 0; i < n; ++i) t[i] = traj.states[i].t;
        const double span = t.back() - t.front();
        const double t_span = (span > 0.0) ? span : 1.0;
        for (std::size_t i = 0; i < n; ++i) {
            const Vec3& r = traj.states[i].r;
            // Step follows the time scale the samples resolve; time_derivative_step only
            // enlarges it enough to survive floating-point timestamp resolution. Tying it to
            // |t| would make the stencil error grow with the absolute start time.
            double gap = t_span;
            if (i > 0 && t[i] - t[i - 1] > 0.0) gap = std::min(gap, t[i] - t[i - 1]);
            if (i + 1 < n && t[i + 1] - t[i] > 0.0) gap = std::min(gap, t[i + 1] - t[i]);
            const double d = detail::time_derivative_step(t[i], gap);
            dUdt[i] = (-U(t[i] + 2.0 * d, r) + 8.0 * U(t[i] + d, r) - 8.0 * U(t[i] - d, r) +
                       U(t[i] - 2.0 * d, r)) / (12.0 * d);
        }
        dUdt_int = detail::cumulative_integral(t, dUdt);
    }

    const double E0 = total_energy(traj.mass, traj.states.front(), U);
    const double U0 = detail::potential_at(U, traj.states.front().t, traj.states.front().r);

    // Scale = max_i of (T_i, |U_i - U_0|, |W_nc[i]|, |integral dU/dt|_i), built only from kinetic
    // energy and differences of U. It omits |E_0| and |E_i - E_0|: E_i - E_0 can be the residual
    // itself, so including it would hide a real error.
    double scale = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        const State& s = traj.states[i];
        scale = std::max({scale, kinetic_energy(traj.mass, s.v),
                          std::fabs(detail::potential_at(U, s.t, s.r) - U0), std::fabs(W[i]),
                          std::fabs(dUdt_int[i])});
    }
    if (!(scale > 0.0)) scale = 1.0;  // everything zero: 1 J, as in energy_drift

    for (std::size_t i = 0; i < n; ++i) {
        const double dE = total_energy(traj.mass, traj.states[i], U) - E0;
        residual.push_back((dE - W[i] - dUdt_int[i]) / scale);
    }
    return residual;
}

/// U(r) = m g r.y: potential energy for forces::UniformGravity's default convention (g points
/// in -y). Pass g as a positive magnitude (e.g. constants::g_earth): F = -dU/dr is then
/// (0, -m g, 0).
/// @param mass particle mass [kg]
/// @param g    gravitational acceleration magnitude [m/s^2]
[[nodiscard]] inline auto uniform_gravity_U(double mass, double g) {
    return [mass, g](const Vec3& r) { return mass * g * r.y; };
}

/// U(r) = 1/2 k |r|^2: potential energy for an isotropic spring at the origin (forces::Spring
/// with anchor = {} and natural_length = 0, i.e. F = -k r).
/// @param k spring constant [N/m]
[[nodiscard]] inline auto spring_U(double k) {
    return [k](const Vec3& r) { return 0.5 * k * norm2(r); };
}

}  // namespace newton::analysis
