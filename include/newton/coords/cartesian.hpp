#pragma once
// newton/coords/cartesian.hpp — conversions from cylindrical and spherical
// polar coordinates to Cartesian (Vec3), and directly between the two polar systems.
// The library simulates in Cartesian; convert at the edges.

#include <cmath>

#include <newton/coords/cylindrical_polar.hpp>
#include <newton/coords/spherical_polar.hpp>
#include <newton/core/vec3.hpp>

namespace newton::coords {

/// Cylindrical -> Cartesian: (rho cos(phi), rho sin(phi), z).
/// @param c point in cylindrical polars: rho [m], phi [rad], z [m]
[[nodiscard]] inline Vec3 to_cartesian(const CylindricalPolar& c) {
    return {c.rho * std::cos(c.phi), c.rho * std::sin(c.phi), c.z};
}

/// Spherical -> Cartesian:
/// (r sin(theta) cos(phi), r sin(theta) sin(phi), r cos(theta)).
/// @param s point in spherical polars: r [m], theta [rad], phi [rad]
[[nodiscard]] inline Vec3 to_cartesian(const SphericalPolar& s) {
    const double rho = s.r * std::sin(s.theta);  // distance from the z axis
    return {rho * std::cos(s.phi), rho * std::sin(s.phi), s.r * std::cos(s.theta)};
}

/// Spherical -> cylindrical, without going through Cartesian:
/// rho = r sin(theta), phi unchanged, z = r cos(theta).
/// The systems share phi; in the half-plane at fixed phi, (r, theta) are plane
/// polars for the point (rho, z), with theta measured from the z axis.
/// @param s point in spherical polars: r [m], theta [rad], phi [rad]
[[nodiscard]] inline CylindricalPolar to_cylindrical(const SphericalPolar& s) {
    return {s.r * std::sin(s.theta), s.phi, s.r * std::cos(s.theta)};
}

/// Cylindrical -> spherical, without going through Cartesian:
/// r = sqrt(rho^2 + z^2), theta = atan2(rho, z), phi unchanged.
/// atan2 is used rather than acos(z / r), which gives NaN at the origin and loses
/// precision near the poles.
/// @param c point in cylindrical polars: rho [m], phi [rad], z [m]
[[nodiscard]] inline SphericalPolar to_spherical(const CylindricalPolar& c) {
    return {std::hypot(c.rho, c.z), std::atan2(c.rho, c.z), c.phi};
}

}  // namespace newton::coords
