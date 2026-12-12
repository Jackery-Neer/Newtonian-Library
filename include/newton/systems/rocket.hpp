#pragma once
// Vertical flight from rest with variable mass. While burning,
//   m(t) = m0 - burn_rate*t,   dv/dt = v_ex*burn_rate/m(t) - g,   dy/dt = v.
// The propellant supply sets the burn time. A separate t_end lets a run stop
// mid-burn or continue in free fall after burnout, for example to find the apex.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

#include <newton/core/constants.hpp>

namespace newton::systems {

struct RocketParams {
    double m0;                      ///< initial (wet) mass [kg]
    double m_dry;                   ///< mass at burnout [kg], 0 < m_dry < m0
    double v_ex;                    ///< exhaust speed relative to the rocket [m/s]
    double burn_rate;               ///< |dm/dt| while burning [kg/s], must be positive
    double g{constants::g_earth};   ///< uniform downward acceleration [m/s^2]
};

struct RocketSample {
    double t;  ///< time since launch [s]
    double m;  ///< instantaneous mass [kg]
    double v;  ///< vertical velocity, positive upward [m/s]
    double y;  ///< altitude above the launch point [m]
};

/// Time to expel all the propellant [s].
[[nodiscard]] inline double burn_time(const RocketParams& rocket) {
    if (!(std::isfinite(rocket.m0) && std::isfinite(rocket.m_dry) &&
          rocket.m_dry > 0.0 && rocket.m0 > rocket.m_dry)) {
        throw std::invalid_argument("burn_time: require finite masses with 0 < m_dry < m0");
    }
    if (!(std::isfinite(rocket.burn_rate) && rocket.burn_rate > 0.0)) {
        throw std::invalid_argument("burn_time: burn_rate must be finite and positive");
    }
    return (rocket.m0 - rocket.m_dry) / rocket.burn_rate;
}

namespace detail {

[[nodiscard]] inline long long rocket_step_count(double span, double dt) {
    const double requested_steps = span / dt;
    const double largest_count = static_cast<double>(std::numeric_limits<long long>::max());
    if (!std::isfinite(requested_steps) || requested_steps >= largest_count) {
        throw std::invalid_argument("simulate_rocket: dt is too small for this duration");
    }
    return std::max<long long>(1, std::llround(requested_steps));
}

[[nodiscard]] inline std::vector<RocketSample> integrate_rocket(
    const RocketParams& rocket, double dt, double t_end, double t_burn) {
    if (!(std::isfinite(rocket.v_ex) && rocket.v_ex >= 0.0)) {
        throw std::invalid_argument("simulate_rocket: v_ex must be finite and non-negative");
    }
    if (!std::isfinite(rocket.g)) {
        throw std::invalid_argument("simulate_rocket: g must be finite");
    }
    if (!(std::isfinite(dt) && dt > 0.0)) {
        throw std::invalid_argument("simulate_rocket: dt must be finite and positive");
    }
    if (!(std::isfinite(t_end) && t_end >= 0.0)) {
        throw std::invalid_argument("simulate_rocket: t_end must be finite and non-negative");
    }

    std::vector<RocketSample> samples{{0.0, rocket.m0, 0.0, 0.0}};
    const auto mass = [&](double t) {
        return t >= t_burn ? rocket.m_dry : rocket.m0 - rocket.burn_rate * t;
    };

    const auto advance = [&](double phase_end, bool burning) {
        const double start = samples.back().t;
        const double span = phase_end - start;
        if (span <= 0.0) return;

        const long long n = rocket_step_count(span, dt);
        const double h = span / static_cast<double>(n);
        samples.reserve(samples.size() + static_cast<std::size_t>(n));

        // The final RK4 stage of the burn still uses thrust. The first stage
        // of the coast starts at the same instant with thrust switched off.
        const auto accel = [&](double t) {
            return burning ? rocket.v_ex * rocket.burn_rate / mass(t) - rocket.g : -rocket.g;
        };
        for (long long i = 1; i <= n; ++i) {
            const auto& s = samples.back();
            const double t_next = i == n ? phase_end : start + static_cast<double>(i) * h;

            const double k1v = accel(s.t);
            const double k1y = s.v;
            const double k2v = accel(s.t + 0.5 * h);
            const double k2y = s.v + 0.5 * h * k1v;
            const double k3v = k2v;  // acceleration depends only on time
            const double k3y = s.v + 0.5 * h * k2v;
            const double k4v = accel(t_next);
            const double k4y = s.v + h * k3v;

            const double v = s.v + (h / 6.0) * (k1v + 2.0 * k2v + 2.0 * k3v + k4v);
            const double y = s.y + (h / 6.0) * (k1y + 2.0 * k2y + 2.0 * k3y + k4y);
            samples.push_back({t_next, mass(t_next), v, y});
        }
    };

    advance(std::min(t_burn, t_end), true);
    advance(t_end, false);
    return samples;
}

}  // namespace detail

/// Simulates through t_end [s], including the initial state and burnout if reached.
/// Each phase uses max(1, round(duration / dt)) equal RK4 steps so that its
/// last sample lands exactly on the phase boundary. dt is nominal, in seconds.
/// @throws std::invalid_argument for nonfinite inputs, invalid masses or burn rate,
///         v_ex < 0, dt <= 0, t_end < 0, or a step count too large to represent.
[[nodiscard]] inline std::vector<RocketSample> simulate_rocket(const RocketParams& rocket, double dt, double t_end) {
    return detail::integrate_rocket(rocket, dt, t_end, burn_time(rocket));
}

/// Simulates only the burn with nominal step dt [s].
[[nodiscard]] inline std::vector<RocketSample> simulate_rocket(const RocketParams& rocket, double dt) {
    const double duration = burn_time(rocket);
    return detail::integrate_rocket(rocket, dt, duration, duration);
}

inline constexpr long long default_rocket_steps = 1000;

/// Simulates only the burn with dt = burn_time(rocket) / 1000.
[[nodiscard]] inline std::vector<RocketSample> simulate_rocket(const RocketParams& rocket) {
    const double duration = burn_time(rocket);
    return detail::integrate_rocket(rocket, duration / default_rocket_steps, duration, duration);
}

}  // namespace newton::systems
