#pragma once
// newton/analysis/momentum.hpp — momentum and angular-momentum diagnostics.
//
// For an isolated system internal forces cancel in pairs, so total linear momentum
// P = sum m_i v_i is conserved. Angular momentum L = sum r_i x p_i is conserved for a free
// particle about any point, and for a system with zero net external torque (e.g. a central force
// about its own centre). These checks complement the energy checks in energy.hpp.

#include <vector>

#include <newton/core/particle.hpp>
#include <newton/core/vec3.hpp>

namespace newton::analysis {

/// Angular momentum about a reference point: ell = (r - about) x (m v). Conserved for a central
/// force taken about its centre, or for a free particle about any fixed point.
/// @param mass  particle mass [kg]
/// @param s     state (r, v, t) to evaluate
/// @param about reference point [m]; defaults to the origin
[[nodiscard]] inline Vec3 angular_momentum(double mass, const State& s, const Vec3& about = {}) {
    return cross(s.r - about, mass * s.v);
}

/// Center of mass R = (1/M) sum m_i r_i, M = sum m_i. Returns the zero vector for an empty list
/// or non-positive total mass (the formula divides by M).
[[nodiscard]] inline Vec3 center_of_mass(const std::vector<Particle>& particles) {
    Vec3 weighted_sum{};
    double total_mass = 0.0;
    for (const Particle& p : particles) {
        weighted_sum += p.mass * p.r;
        total_mass += p.mass;
    }
    if (total_mass <= 0.0) return {};
    return weighted_sum / total_mass;
}

/// Total (linear) momentum P = sum m_i v_i. Only a net external force can change it.
[[nodiscard]] inline Vec3 total_momentum(const std::vector<Particle>& particles) {
    Vec3 sum{};
    for (const Particle& p : particles) sum += p.mass * p.v;
    return sum;
}

}  // namespace newton::analysis
