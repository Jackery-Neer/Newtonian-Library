#pragma once
// newton/core/vec3.hpp — the 3D vector type everything else is built on.
//
// Positions, velocities, accelerations and forces are vectors in R^3;
// 2D problems use z = 0.

#include <cmath>

namespace newton {

struct Vec3 {
    double x{0.0};
    double y{0.0};
    double z{0.0};

    constexpr Vec3& operator+=(const Vec3& o) { x += o.x; y += o.y; z += o.z; return *this; }
    constexpr Vec3& operator-=(const Vec3& o) { x -= o.x; y -= o.y; z -= o.z; return *this; }
    constexpr Vec3& operator*=(double s)      { x *= s;   y *= s;   z *= s;   return *this; }
    constexpr Vec3& operator/=(double s)      { x /= s;   y /= s;   z /= s;   return *this; }
};

[[nodiscard]] constexpr Vec3 operator+(Vec3 a, const Vec3& b) { return a += b; }
[[nodiscard]] constexpr Vec3 operator-(Vec3 a, const Vec3& b) { return a -= b; }
[[nodiscard]] constexpr Vec3 operator*(Vec3 v, double s)      { return v *= s; }
[[nodiscard]] constexpr Vec3 operator*(double s, Vec3 v)      { return v *= s; }
[[nodiscard]] constexpr Vec3 operator/(Vec3 v, double s)      { return v /= s; }
[[nodiscard]] constexpr Vec3 operator-(const Vec3& v)         { return {-v.x, -v.y, -v.z}; }

[[nodiscard]] constexpr bool operator==(const Vec3& a, const Vec3& b) {
    return a.x == b.x && a.y == b.y && a.z == b.z;
}
[[nodiscard]] constexpr bool operator!=(const Vec3& a, const Vec3& b) { return !(a == b); }

/// Dot product: a·b = |a||b|cosθ
[[nodiscard]] constexpr double dot(const Vec3& a, const Vec3& b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

/// Cross product: a×b, right-hand rule. Used for angular momentum ℓ = r×p.
[[nodiscard]] constexpr Vec3 cross(const Vec3& a, const Vec3& b) {
    return {a.y * b.z - a.z * b.y,
            a.z * b.x - a.x * b.z,
            a.x * b.y - a.y * b.x};
}

/// Squared magnitude |v|² (no sqrt).
[[nodiscard]] constexpr double norm2(const Vec3& v) { return dot(v, v); }

/// Magnitude |v|.
[[nodiscard]] inline double norm(const Vec3& v) { return std::sqrt(norm2(v)); }

/// Unit vector v/|v|; returns the zero vector for a zero vector instead of NaN.
[[nodiscard]] inline Vec3 normalized(const Vec3& v) {
    const double n2 = norm2(v);
    if (n2 <= 0.0) return {};
    return v / std::sqrt(n2);
}

}  // namespace newton
