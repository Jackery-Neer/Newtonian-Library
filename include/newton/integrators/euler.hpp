#pragma once
// newton/integrators/euler.hpp — explicit (forward) Euler.
//
// Solves r' = v, v' = a = F(t, r, v)/m by stepping along the derivative at the OLD state:
//
//   a_n     = F(t_n, r_n, v_n) / m
//   r_{n+1} = r_n + dt * v_n
//   v_{n+1} = v_n + dt * a_n
//
// On the undamped oscillator x'' = -omega^2 x each step multiplies the energy by
// exactly (1 + (omega*dt)^2), so the energy grows exponentially for every dt: the
// step follows the tangent to the phase-plane circle and always lands outside it.
// Useful as a foil for the other integrators, not as a default.

#include <newton/core/particle.hpp>

namespace newton::integrators {

/// One step of explicit (forward) Euler.
/// First-order accurate (global error O(dt)); exact only for zero-force motion.
/// @param s      current state (r, v, t)
/// @param mass   particle mass [kg]
/// @param dt     step size [s]
/// @param force  callable: Vec3 operator()(double t, const Vec3& r, const Vec3& v) const, returns force [N]
/// @returns the state at s.t + dt
template <class Force>
[[nodiscard]] State euler_step(const State& s, double mass, double dt, Force&& force) {
    const Vec3 a = force(s.t, s.r, s.v) / mass;  // evaluated once, at the OLD (r, v)
    return State{s.r + dt * s.v, s.v + dt * a, s.t + dt};
}

}  // namespace newton::integrators
