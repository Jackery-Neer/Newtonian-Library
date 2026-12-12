#pragma once
// newton/forces/drag.hpp — fluid resistance f(v) = b|v| + c|v|^2 opposing the velocity.
// The linear term dominates for small, slow objects (viscous); the quadratic term
// for everyday projectiles (turbulent).

#include <newton/core/constants.hpp>
#include <newton/core/vec3.hpp>

namespace newton::forces {

/// Linear (viscous/Stokes) drag: F = -b v.
/// For b >= 0 the power P = -b |v|² is nonpositive.
struct LinearDrag {
    double b{0.0};  // linear drag coefficient [kg/s]

    [[nodiscard]] Vec3 operator()(double /*t*/, const Vec3& /*r*/, const Vec3& v) const {
        return -b * v;
    }
};

/// Quadratic (turbulent) drag: F = -c |v| v.
/// For c >= 0 the power P = -c |v|³ is nonpositive.
struct QuadraticDrag {
    double c{0.0};  // quadratic drag coefficient [kg/m]

    [[nodiscard]] Vec3 operator()(double /*t*/, const Vec3& /*r*/, const Vec3& v) const {
        return -c * norm(v) * v;
    }
};

/// Linear drag coefficient for a smooth sphere in air at STP,
/// b = sphere_air_beta * D, from the diameter D [m].
[[nodiscard]] inline double linear_drag_sphere_air(double D) {
    return constants::sphere_air_beta * D;
}

/// Quadratic drag coefficient for a smooth sphere in air at STP,
/// c = sphere_air_gamma * D^2, from the diameter D [m].
[[nodiscard]] inline double quadratic_drag_sphere_air(double D) {
    return constants::sphere_air_gamma * D * D;
}

}  // namespace newton::forces
