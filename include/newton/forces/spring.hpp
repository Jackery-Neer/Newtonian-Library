#pragma once
// newton/forces/spring.hpp — Hooke's law forces, isotropic and anisotropic.

#include <newton/core/vec3.hpp>

namespace newton::forces {

/// Hooke's-law spring toward an anchor: F = -k (|d| - natural_length) d_hat, d = r - anchor.
/// natural_length = 0 gives the isotropic oscillator F = -k d. At d = 0 the force is 0, not
/// NaN, because normalized() returns zero for a zero vector.
struct Spring {
    double k{1.0};              // spring constant [N/m]
    Vec3   anchor{};            // anchor point [m]
    double natural_length{0.0}; // rest length [m]

    [[nodiscard]] Vec3 operator()(double /*t*/, const Vec3& r, const Vec3& /*v*/) const {
        const Vec3 d = r - anchor;
        return -k * (norm(d) - natural_length) * normalized(d);
    }
};

/// Anisotropic spring about the origin with a constant per axis:
/// F = (-kx x, -ky y, -kz z). The axes decouple into independent 1D oscillators;
/// the motion traces a closed Lissajous figure only for rational frequency ratios.
struct AnisotropicSpring {
    double kx{1.0}, ky{1.0}, kz{1.0};  // spring constants [N/m], one per axis

    [[nodiscard]] Vec3 operator()(double /*t*/, const Vec3& r, const Vec3& /*v*/) const {
        return {-kx * r.x, -ky * r.y, -kz * r.z};
    }
};

}  // namespace newton::forces
