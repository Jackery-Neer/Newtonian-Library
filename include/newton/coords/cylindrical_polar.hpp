#pragma once
// newton/coords/cylindrical_polar.hpp — cylindrical polar coordinates
// (rho, phi, z) and the conversion into them from Cartesian.
//
// Plane polars with the z axis left alone. rho is the distance from the z axis
// (not from the origin); phi is the angle around z from +x toward +y; z is
// unchanged. phi is the same angle as in spherical_polar.hpp.
// This is a label for a location, not a Vec3: it has no arithmetic.

#include <cmath>

#include <newton/core/vec3.hpp>

namespace newton::coords {

/// A point in cylindrical polar coordinates.
struct CylindricalPolar {
    double rho{0.0};  ///< distance from the z axis [m], >= 0
    double phi{0.0};  ///< angle around z, from +x toward +y [rad], in [-pi, pi]
    double z{0.0};    ///< height along the z axis [m]
};

/// Cartesian -> cylindrical: rho = sqrt(x^2 + y^2), phi = atan2(y, x), z = z.
/// phi uses atan2(y, x) rather than atan(y / x), which cannot tell (1, 1) from
/// (-1, -1). On the z axis phi is undefined; atan2 returns a finite angle, and
/// it converts back to the same point because rho = 0.
/// @param v position [m]
[[nodiscard]] inline CylindricalPolar to_cylindrical(const Vec3& v) {
    return {std::hypot(v.x, v.y), std::atan2(v.y, v.x), v.z};
}

}  // namespace newton::coords
