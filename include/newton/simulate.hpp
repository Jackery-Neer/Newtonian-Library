#pragma once
// Advance a constant-mass particle on a fixed time grid. The last step
// can be shorter to reach t_end or an event crossing.

#include <cmath>       // std::floor, std::isfinite
#include <cstddef>     // std::size_t
#include <limits>      // std::numeric_limits
#include <stdexcept>   // std::invalid_argument, std::logic_error

#include <newton/core/particle.hpp>
#include <newton/core/trajectory.hpp>
#include <newton/integrators/euler.hpp>
#include <newton/integrators/rk4.hpp>
#include <newton/integrators/semi_implicit_euler.hpp>
#include <newton/integrators/velocity_verlet.hpp>

namespace newton {

/// Which one-step integrator simulate()/simulate_until() uses (see newton/integrators/).
enum class Method { Euler, SemiImplicitEuler, VelocityVerlet, RK4 };

/// Options for a single simulate()/simulate_until() run.
struct SimOptions {
    double t0{0.0};                  ///< start time [s]
    double t_end{1.0};                ///< end time [s]
    double dt{1e-3};                  ///< step size [s]; choose from the fastest timescale, e.g.
                                       ///< period/100 for an oscillator.
    Method method{Method::RK4};
    int    record_every{1};           ///< record every Nth step; the first and last states are
                                       ///< always recorded, without duplicates.
};

namespace detail {

/// A run is zero or more full dt steps plus, when the interval is not a multiple of dt, one
/// shorter terminal step, so the run ends exactly at t_end.
struct SimulationStepPlan {
    long long full_steps{0};
    double terminal_dt{0.0};

    [[nodiscard]] bool has_terminal_step() const { return terminal_dt > 0.0; }
    [[nodiscard]] long long total_steps() const {
        return full_steps + (has_terminal_step() ? 1 : 0);
    }
};

/// Validates t0, t_end and dt (finite, t_end >= t0, dt > 0) before a step count is derived.
inline void validate_simulation_time_options(const SimOptions& opt) {
    if (!std::isfinite(opt.t0) || !std::isfinite(opt.t_end)) {
        throw std::invalid_argument("newton::SimOptions requires finite t0 and t_end");
    }
    if (opt.t_end < opt.t0) {
        throw std::invalid_argument("newton::SimOptions requires t_end >= t0");
    }
    if (!std::isfinite(opt.dt) || !(opt.dt > 0.0)) {
        throw std::invalid_argument("newton::SimOptions requires a finite dt > 0");
    }
}

/// Splits [t0, t_end] into full dt steps plus at most one shorter final step. Callers form
/// step times as t0 + i*dt rather than accumulating t += dt, so rounding error does not compound.
[[nodiscard]] inline SimulationStepPlan make_step_plan(const SimOptions& opt) {
    validate_simulation_time_options(opt);

    const double span = opt.t_end - opt.t0;
    if (!std::isfinite(span)) {
        throw std::invalid_argument("newton::SimOptions interval is too large to simulate");
    }

    const double quotient = span / opt.dt;
    if (!std::isfinite(quotient)) {
        throw std::invalid_argument("newton::SimOptions would require too many steps");
    }

    const double full_steps_as_double = std::floor(quotient);
    if (full_steps_as_double >= static_cast<double>(std::numeric_limits<long long>::max())) {
        throw std::invalid_argument("newton::SimOptions would require too many steps");
    }

    long long full_steps = static_cast<long long>(full_steps_as_double);
    double full_end = opt.t0 + static_cast<double>(full_steps) * opt.dt;
    if (!std::isfinite(full_end)) {
        throw std::invalid_argument("newton::SimOptions interval cannot be represented at this dt");
    }

    // A quotient that rounded slightly upward can put the last full step past t_end; back up one
    // step and fold it into the shortened final step.
    if (full_end > opt.t_end) {
        --full_steps;
        full_end = opt.t0 + static_cast<double>(full_steps) * opt.dt;
        if (!std::isfinite(full_end) || full_end > opt.t_end) {
            throw std::invalid_argument("newton::SimOptions interval cannot be represented at this dt");
        }
    }

    const double terminal_dt = opt.t_end - full_end;
    if (terminal_dt < 0.0) {
        throw std::invalid_argument("newton::SimOptions interval cannot be represented at this dt");
    }
    return {full_steps, terminal_dt};
}

[[nodiscard]] inline bool opposite_sign(double a, double b) {
    return (a < 0.0 && b > 0.0) || (a > 0.0 && b < 0.0);
}

constexpr int kEventBisectionIterations = 40;

/// True if two event times differ only by roundoff plus the bisection resolution. Used only
/// after a sign-change bracket exists, so a root at a step boundary does not produce a second,
/// nearly coincident final sample.
[[nodiscard]] inline bool same_time_to_roundoff(double a, double b, double step_dt) {
    constexpr double kEndpointSnapUlps = 64.0;
    const double scale = std::fmax(std::fabs(step_dt), std::fmax(std::fabs(a), std::fabs(b)));
    const double roundoff = kEndpointSnapUlps * std::numeric_limits<double>::epsilon() * scale;
    const double bisection_resolution = std::ldexp(std::fabs(step_dt), -kEventBisectionIterations);
    return std::fabs(a - b) <= roundoff + bisection_resolution;
}

/// Internal: one step of the requested integrator (also used by simulate_until() to re-step at
/// a bisected dt). Throws std::logic_error for a Method value outside the enum.
template <class Force>
[[nodiscard]] inline State dispatch_step(Method method, const State& s, double mass,
                                          double dt, Force&& force) {
    switch (method) {
        case Method::Euler:             return integrators::euler_step(s, mass, dt, force);
        case Method::SemiImplicitEuler: return integrators::semi_implicit_euler_step(s, mass, dt, force);
        case Method::VelocityVerlet:    return integrators::velocity_verlet_step(s, mass, dt, force);
        case Method::RK4:               return integrators::rk4_step(s, mass, dt, force);
    }
    throw std::logic_error("newton::detail::dispatch_step: unknown Method");
}

}  // namespace detail

/// Fixed-step time loop: integrates a Particle under `force` from opt.t0 to opt.t_end and
/// returns the recorded Trajectory. Throws std::invalid_argument for a non-finite or reversed
/// interval, dt <= 0, or a step count too large to represent.
///
/// Step times use t0 + i*dt to avoid accumulated roundoff. The final step
/// is shortened if needed to land on t_end.
template <class Force>
[[nodiscard]] Trajectory simulate(const Particle& p, Force&& force, const SimOptions& opt) {
    const detail::SimulationStepPlan plan = detail::make_step_plan(opt);
    const long long n = plan.total_steps();
    // record_every <= 0 falls back to recording every step (it feeds a modulo below).
    const int stride = opt.record_every > 0 ? opt.record_every : 1;

    Trajectory traj;
    traj.mass = p.mass;
    traj.states.reserve(static_cast<std::size_t>(n / stride) + 2);

    State s = p.initial_state(opt.t0);
    traj.states.push_back(s);  // index 0 (the initial state) is always recorded

    for (long long i = 0; i < n; ++i) {
        const bool is_terminal_step = plan.has_terminal_step() && i == plan.full_steps;
        const double step_dt = is_terminal_step ? plan.terminal_dt : opt.dt;
        s = detail::dispatch_step(opt.method, s, p.mass, step_dt, force);
        s.t = is_terminal_step ? opt.t_end
                               : opt.t0 + static_cast<double>(i + 1) * opt.dt;

        const bool is_last_step = (i + 1 == n);
        // i+1 runs over 1..n, so the initial sample is never duplicated; is_last_step records the
        // final sample even when the stride doesn't land on it.
        if (is_last_step || (i + 1) % stride == 0) {
            traj.states.push_back(s);
        }
    }
    return traj;
}

/// Event-terminated run: integrates like simulate() (same exceptions), but stops when
/// `event(state)` changes sign between two consecutive steps, or is exactly zero after the run
/// has left its starting surface.
///
/// Refine a bracketed crossing by repeating the integrator step at 40
/// successive bisection points. Crossings in either direction count.
/// Multiple crossings within one step can be missed. Without a crossing,
/// the run continues to t_end.
/// @param event  callable: double operator()(const State&) const; its sign change (not its
///               magnitude) stops the run.
template <class Force, class EventFn>
[[nodiscard]] Trajectory simulate_until(const Particle& p, Force&& force, const SimOptions& opt,
                                         EventFn&& event) {
    const detail::SimulationStepPlan plan = detail::make_step_plan(opt);
    const long long n = plan.total_steps();
    const int stride = opt.record_every > 0 ? opt.record_every : 1;

    Trajectory traj;
    traj.mass = p.mass;
    traj.states.reserve(static_cast<std::size_t>(n / stride) + 2);

    State s = p.initial_state(opt.t0);
    traj.states.push_back(s);
    double e_prev = event(s);
    // Starting on an event surface is common (a projectile launched from the ground); an exact
    // zero is treated as an event only after the trajectory has left that surface.
    bool event_has_left_initial_surface = e_prev != 0.0;

    for (long long i = 0; i < n; ++i) {
        const State s_prev = s;  // the bisection below always re-steps from here
        const bool is_terminal_step = plan.has_terminal_step() && i == plan.full_steps;
        const double step_dt = is_terminal_step ? plan.terminal_dt : opt.dt;
        State s_next = detail::dispatch_step(opt.method, s_prev, p.mass, step_dt, force);
        s_next.t = is_terminal_step ? opt.t_end
                                    : opt.t0 + static_cast<double>(i + 1) * opt.dt;
        const double e_next = event(s_next);

        // An exactly-zero endpoint is an event; record it directly instead of bisecting.
        if (event_has_left_initial_surface && e_next == 0.0) {
            traj.states.push_back(s_next);
            return traj;
        }

        // Opposite signs bracket a root inside this step (compared without multiplying values).
        if (detail::opposite_sign(e_prev, e_next)) {
            double lo = 0.0;       // event(step(s_prev, lo)) has e_prev's sign, by construction
            double hi = step_dt;   // event(step(s_prev, hi)) == e_next, the opposite sign
            State s_mid = s_next;
            for (int iter = 0; iter < detail::kEventBisectionIterations; ++iter) {
                const double mid = 0.5 * (lo + hi);
                s_mid = detail::dispatch_step(opt.method, s_prev, p.mass, mid, force);
                s_mid.t = s_prev.t + mid;
                const double e_mid = event(s_mid);
                if (e_mid == 0.0 || detail::opposite_sign(e_prev, e_mid)) {
                    hi = mid;  // s_mid is already on (or past) the far side: root is in (lo, mid]
                } else {
                    lo = mid;  // s_mid is still on the near side: root is in (mid, hi]
                }
            }

            // A root exactly at a sampled endpoint can evaluate a few ULPs to either side of zero,
            // so bisection returns a state only roundoff from that endpoint. Reuse the endpoint
            // instead of adding a meaningless tiny final interval.
            if (detail::same_time_to_roundoff(s_mid.t, s_prev.t, step_dt)) {
                if (traj.states.back().t != s_prev.t) traj.states.push_back(s_prev);
                return traj;
            }
            if (detail::same_time_to_roundoff(s_mid.t, s_next.t, step_dt)) {
                traj.states.push_back(s_next);
                return traj;
            }
            traj.states.push_back(s_mid);
            return traj;
        }

        s = s_next;
        e_prev = e_next;
        if (e_prev != 0.0) event_has_left_initial_surface = true;

        const bool is_last_step = (i + 1 == n);
        if (is_last_step || (i + 1) % stride == 0) {
            traj.states.push_back(s);
        }
    }
    return traj;  // event never fired: identical behaviour to simulate()
}

namespace events {

/// Event function for simulate_until(): height above y = y_level. Its positive-to-negative
/// sign change marks a falling particle reaching that height (ground impact).
/// @param y_level ground height [m]
[[nodiscard]] inline auto ground_impact(double y_level = 0.0) {
    return [y_level](const State& s) { return s.r.y - y_level; };
}

/// Event function for simulate_until(): vertical velocity. Its positive-to-negative sign
/// change marks the apex, where v.y passes through zero.
[[nodiscard]] inline auto apex() {
    return [](const State& s) { return s.v.y; };
}

}  // namespace events

}  // namespace newton
