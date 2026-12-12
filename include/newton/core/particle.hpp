#pragma once
// newton/core/particle.hpp — the state of a point mass.
//
// Newton's second law m r̈ = F(t, r, ṙ) is recast as a first-order system in
// (r, v):  dr/dt = v,  dv/dt = F(t, r, v)/m. `State` is that pair plus its time.

#include <newton/core/vec3.hpp>

namespace newton {

/// A snapshot of a particle's motion: position, velocity, and the time at
/// which they hold.
struct State {
    Vec3   r{};      ///< position [m]
    Vec3   v{};      ///< velocity [m/s]
    double t{0.0};   ///< time [s]
};

/// A point mass with initial conditions.
struct Particle {
    double mass{1.0};  ///< mass [kg], must be > 0
    Vec3   r{};        ///< initial position [m]
    Vec3   v{};        ///< initial velocity [m/s]

    /// The particle's initial conditions as a State at t = t0.
    [[nodiscard]] constexpr State initial_state(double t0 = 0.0) const {
        return {r, v, t0};
    }
};

/// Linear momentum p = m v.
[[nodiscard]] constexpr Vec3 momentum(const Particle& p) { return p.mass * p.v; }

}  // namespace newton
