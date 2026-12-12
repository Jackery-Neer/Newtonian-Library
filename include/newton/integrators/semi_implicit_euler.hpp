#pragma once
// newton/integrators/semi_implicit_euler.hpp — symplectic Euler (Euler–Cromer).
//
// Update velocity first, then use it for position. For a harmonic oscillator
// this preserves phase-space area and bounds the energy when 0 < omega*dt < 2.
// A central force conserves angular momentum to roundoff.

#include <newton/core/particle.hpp>

namespace newton::integrators {

/// One step of semi-implicit (symplectic) Euler, a.k.a. Euler–Cromer.
/// First-order global accuracy with one force evaluation per step.
/// @param s      current state (r, v, t)
/// @param mass   particle mass [kg]
/// @param dt     step size [s]
/// @param force  callable: Vec3 operator()(double t, const Vec3& r, const Vec3& v) const, returns force [N]
/// @returns the state at s.t + dt
template <class Force>
[[nodiscard]] State semi_implicit_euler_step(const State& s, double mass, double dt, Force&& force) {
    const Vec3 a = force(s.t, s.r, s.v) / mass;  // evaluated at the OLD (r, v), same as forward Euler
    const Vec3 v_new = s.v + dt * a;              // velocity first...
    const Vec3 r_new = s.r + dt * v_new;          // ...then position, using the NEW velocity
    return State{r_new, v_new, s.t + dt};
}

}  // namespace newton::integrators
