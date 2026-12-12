#pragma once
// Momentum conservation for the rocket and its exhaust gives m dv/dt = -ṁ v_ex + F_ext.

#include <cmath>

namespace newton::analytic {

/// The Tsiolkovsky equation gives the change in velocity in free space, Δv = v_ex ln(m0/m).
/// @param v_ex exhaust speed relative to the rocket [m/s]
/// @param m0   initial (wet) mass [kg]
/// @param m    current mass [kg], 0 < m <= m0
[[nodiscard]] inline double tsiolkovsky_delta_v(double v_ex, double m0, double m) {
    return v_ex * std::log(m0 / m);
}

/// Vertical velocity from rest for a constant burn rate in uniform gravity.
/// At burnout m = m_dry > 0. Afterward, velocity decreases by g per second
/// while mass stays fixed, so this formula applies only through burnout.
/// @param v_ex      exhaust speed relative to the rocket [m/s]
/// @param m0        initial (wet) mass [kg]
/// @param burn_rate mass flow rate |dm/dt| while burning [kg/s], > 0
/// @param g         gravitational acceleration [m/s^2]
/// @param t         elapsed burn time [s], 0 <= t <= (m0 - m_dry) / burn_rate
[[nodiscard]] inline double rocket_velocity_gravity(double v_ex, double m0, double burn_rate, double g,
                                                     double t) {
    return tsiolkovsky_delta_v(v_ex, m0, m0 - burn_rate * t) - g * t;
}

}  // namespace newton::analytic
