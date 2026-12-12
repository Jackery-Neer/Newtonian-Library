#pragma once
// newton/analytic/projectile.hpp — vacuum projectile motion.
//
// With gravity the only force, x and y decouple into constant-acceleration problems
// (a_x = 0, a_y = -g), giving the parabola: a degree-2 polynomial in t.

#include <cmath>

#include <newton/core/constants.hpp>
#include <newton/core/vec3.hpp>

namespace newton::analytic {

/// Horizontal range on level ground: R = v0² sin(2θ) / g. Maximal at θ = 45°, where R = v0²/g.
/// @param v0    launch speed [m/s]
/// @param theta launch angle above horizontal [rad]
/// @param g     gravitational acceleration [m/s^2], defaults to Earth's
[[nodiscard]] inline double range(double v0, double theta, double g = constants::g_earth) {
    return v0 * v0 * std::sin(2.0 * theta) / g;
}

/// Apex height above the launch point: h = v0² sin²θ / (2g).
/// @param v0    launch speed [m/s]
/// @param theta launch angle above horizontal [rad]
/// @param g     gravitational acceleration [m/s^2], defaults to Earth's
[[nodiscard]] inline double apex_height(double v0, double theta, double g = constants::g_earth) {
    const double s = std::sin(theta);
    return v0 * v0 * s * s / (2.0 * g);
}

/// Time of flight back to launch height: T = 2 v0 sinθ / g.
/// @param v0    launch speed [m/s]
/// @param theta launch angle above horizontal [rad]
/// @param g     gravitational acceleration [m/s^2], defaults to Earth's
[[nodiscard]] inline double time_of_flight(double v0, double theta, double g = constants::g_earth) {
    return 2.0 * v0 * std::sin(theta) / g;
}

/// Position at time t, launched from the origin: x = v0 cosθ · t,
/// y = v0 sinθ · t - ½ g t². z is always 0 (planar trajectory).
/// @param t     elapsed time since launch [s]
/// @param v0    launch speed [m/s]
/// @param theta launch angle above horizontal [rad]
/// @param g     gravitational acceleration [m/s^2], defaults to Earth's
[[nodiscard]] inline Vec3 position(double t, double v0, double theta, double g = constants::g_earth) {
    return {v0 * std::cos(theta) * t, v0 * std::sin(theta) * t - 0.5 * g * t * t, 0.0};
}

}  // namespace newton::analytic
