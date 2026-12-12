#pragma once
// newton/integrators/velocity_verlet.hpp — kick-drift-kick Verlet.
//
// For a static conservative force the two half kicks surrounding a full
// position update give a symplectic, time-reversible step. For velocity-
// dependent forces, predict the final velocity using the initial acceleration.
// Its O(dt²) error contributes O(dt³) to the last kick for smooth forces.

#include <newton/core/particle.hpp>

namespace newton::integrators {

/// One step of velocity Verlet (kick-drift-kick) with predictor-corrector velocity
/// handling, so velocity-dependent forces stay second order.
/// Second-order accurate (global error O(dt^2)) in r and v; exact for constant
/// acceleration at any dt.
/// @param s      current state (r, v, t)
/// @param mass   particle mass [kg]
/// @param dt     step size [s]
/// @param force  callable: Vec3 operator()(double t, const Vec3& r, const Vec3& v) const, returns force [N]
/// @returns the state at s.t + dt
template <class Force>
[[nodiscard]] State velocity_verlet_step(const State& s, double mass, double dt, Force&& force) {
    const Vec3 a_n = force(s.t, s.r, s.v) / mass;      // force eval #1, at the OLD state

    const Vec3 v_half = s.v + 0.5 * dt * a_n;          // half kick
    const Vec3 r_new = s.r + dt * v_half;               // full drift

    const Vec3 v_pred = v_half + 0.5 * dt * a_n;        // predictor: explicit estimate of v_{n+1}
    const Vec3 a_new = force(s.t + dt, r_new, v_pred) / mass;  // force eval #2, at the NEW (r, v_pred)

    const Vec3 v_new = v_half + 0.5 * dt * a_new;       // corrector: real half kick with a_{n+1}

    return State{r_new, v_new, s.t + dt};
}

}  // namespace newton::integrators
