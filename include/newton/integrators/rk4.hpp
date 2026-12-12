#pragma once
// newton/integrators/rk4.hpp — classic 4th-order Runge-Kutta.
//
// For y = (r, v) and y′ = (v, F/m), combine slopes at the start, two
// predicted midpoints and the end with weights (1, 2, 2, 1)/6.
// For an undamped oscillator at small dt the relative energy loss per
// step is approximately (omega*dt)^6/72.

#include <newton/core/particle.hpp>

namespace newton::integrators {

/// One step of classic (4-stage) Runge-Kutta, RK4.
/// Fourth-order accurate (global error O(dt^4)); 4 force evaluations per step; not symplectic.
/// @param s      current state (r, v, t)
/// @param mass   particle mass [kg]
/// @param dt     step size [s]
/// @param force  callable: Vec3 operator()(double t, const Vec3& r, const Vec3& v) const, returns force [N]
/// @returns the state at s.t + dt
template <class Force>
[[nodiscard]] State rk4_step(const State& s, double mass, double dt, Force&& force) {
    // Stage 1: at the state itself.
    const Vec3 k1r = s.v;
    const Vec3 k1v = force(s.t, s.r, s.v) / mass;

    // Stage 2: at the midpoint, predicted using stage 1.
    const Vec3 k2r = s.v + 0.5 * dt * k1v;
    const Vec3 k2v = force(s.t + 0.5 * dt, s.r + 0.5 * dt * k1r, s.v + 0.5 * dt * k1v) / mass;

    // Stage 3: at the midpoint again, predicted using stage 2.
    const Vec3 k3r = s.v + 0.5 * dt * k2v;
    const Vec3 k3v = force(s.t + 0.5 * dt, s.r + 0.5 * dt * k2r, s.v + 0.5 * dt * k2v) / mass;

    // Stage 4: at the endpoint, predicted using stage 3. k4r is not needed by name:
    // it is absorbed into the collapsed position update below.
    const Vec3 k4v = force(s.t + dt, s.r + dt * k3r, s.v + dt * k3v) / mass;

    // Collapsed position update: since each k_ir = v_n + (multiple of dt)*k_jv,
    // (dt/6)*(k1r + 2*k2r + 2*k3r + k4r) = dt*v_n + (dt^2/6)*(k1v + k2v + k3v) exactly.
    const Vec3 r_new = s.r + dt * s.v + (dt * dt / 6.0) * (k1v + k2v + k3v);

    const Vec3 v_new = s.v + (dt / 6.0) * (k1v + 2.0 * k2v + 2.0 * k3v + k4v);

    return State{r_new, v_new, s.t + dt};
}

}  // namespace newton::integrators
