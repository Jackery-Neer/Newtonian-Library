#pragma once
// newton/forces/gravity.hpp — uniform and point-mass gravity. Both are position-only forces.

#include <cmath>

#include <newton/core/constants.hpp>
#include <newton/core/vec3.hpp>

namespace newton::forces {

/// Uniform gravitational field: F = m g, constant everywhere; valid near a planet's
/// surface. Default g points in -y (y is up) with magnitude g_earth.
struct UniformGravity {
    double mass{1.0};                                  // [kg]
    Vec3   g{0.0, -constants::g_earth, 0.0};           // [m/s^2]

    [[nodiscard]] Vec3 operator()(double /*t*/, const Vec3& /*r*/, const Vec3& /*v*/) const {
        return mass * g;
    }
};

/// Newtonian point-mass gravity: F = -G M m (r - center) / |r - center|^3, attractive
/// toward the central body. G and M are stored as the single product GM.
///
/// Optional Plummer softening `eps` replaces |d|^2 with (|d|^2 + eps^2) in the
/// denominator, capping the force as d -> 0. This changes the physics inside
/// r ~ eps; leave eps = 0 for the exact inverse-square law.
struct PointGravity {
    double GM{1.0};        // G * (central mass) [m^3/s^2]
    double mass{1.0};      // orbiting particle's mass [kg]
    Vec3   center{};       // position of the attracting body [m]
    double softening{0.0}; // Plummer eps [m]

    [[nodiscard]] Vec3 operator()(double /*t*/, const Vec3& r, const Vec3& /*v*/) const {
        const Vec3 d = r - center;                    // vector from center to particle
        const double denom = std::pow(norm2(d) + softening * softening, 1.5);
        if (denom <= 0.0) return {};                  // guard: particle exactly at an unsoftened center
        return (-GM * mass / denom) * d;
    }
};

}  // namespace newton::forces
