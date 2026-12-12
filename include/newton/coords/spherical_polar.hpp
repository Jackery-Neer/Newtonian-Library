#pragma once
// newton/coords/spherical_polar.hpp — spherical polar coordinates
// (r, theta, phi) and the conversion into them from Cartesian.
//
// Physics convention:
//   r      distance from the origin                     [0, inf)
//   theta  polar angle, measured DOWN from the +z axis  [0, pi]
//   phi    azimuthal angle around z, from +x toward +y  [-pi, pi]
//
//   x = r sin(theta) cos(phi),   y = r sin(theta) sin(phi),   z = r cos(theta)
//
// Many math texts swap the names theta and phi. phi is the same angle as in
// cylindrical_polar.hpp. Like CylindricalPolar, this is a label, not a Vec3.

#include <cmath>

#include <newton/core/vec3.hpp>

namespace newton::coords {

/// A point in spherical polar coordinates (physics convention).
struct SphericalPolar {
    double r{0.0};      ///< distance from the origin [m], >= 0
    double theta{0.0};  ///< polar angle down from +z [rad], in [0, pi]
    double phi{0.0};    ///< azimuthal angle around z, from +x toward +y [rad], in [-pi, pi]
};

/// Cartesian -> spherical:
///   r = sqrt(rho^2 + z^2),  theta = atan2(rho, z),  phi = atan2(y, x),
/// where rho = sqrt(x^2 + y^2) is the distance from the z axis.
/// atan2 preserves precision near the poles. Azimuth is undefined on
/// the z axis and both angles are arbitrary at the origin.
/// @param v position [m]
[[nodiscard]] inline SphericalPolar to_spherical(const Vec3& v) {
    const double rho = std::hypot(v.x, v.y);  // distance from the z axis
    return {std::hypot(rho, v.z), std::atan2(rho, v.z), std::atan2(v.y, v.x)};
}

}  // namespace newton::coords
