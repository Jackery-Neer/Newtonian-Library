#pragma once
// newton/fields/derivatives.hpp — numerical gradient, Jacobian, curl and divergence of fields.
//
// A scalar field is a callable double U(const Vec3& r); a vector field is a callable
// Vec3 F(const Vec3& r). Fields depend on position only; a Force F(t, r, v) becomes a field
// by freezing t and v: [&](const Vec3& r) { return force(t, r, Vec3{}); }
//
// Method: 5-point central differences (4th order), step h = 1e-4 * max(|r|, length_scale).

#include <algorithm>
#include <cmath>
#include <type_traits>

#include <newton/core/vec3.hpp>

namespace newton::fields {

/// Default finite-difference step h = 1e-4 * max(|r|, length_scale)   [m].
///
/// Truncation error scales as h⁴ and rounding error as ε/h. Set length_scale
/// to the size of the smallest feature near the origin so the stencil resolves it.
///
/// @param r            evaluation point [m]
/// @param length_scale smallest distance over which the field changes appreciably [m]
[[nodiscard]] inline double default_step(const Vec3& r, double length_scale = 1.0) {
    return 1e-4 * std::max(norm(r), length_scale);
}

/// The nine first partial derivatives of a vector field F, stored as columns:
/// dx = dF/dx = (dFx/dx, dFy/dx, dFz/dx), likewise dy and dz. So J.dx.y is dFy/dx.
///
/// J_ij = dF_i/dx_j. Its antisymmetric part is the curl, its trace is the divergence. For
/// F = -grad U it is minus the Hessian of U, which is symmetric; that symmetry is curl F = 0.
struct Jacobian {
    Vec3 dx{};  // dF/dx [F-units per m]
    Vec3 dy{};  // dF/dy
    Vec3 dz{};  // dF/dz
};

/// Curl from a Jacobian: curl F = (dFz/dy - dFy/dz, dFx/dz - dFz/dx, dFy/dx - dFx/dy)
/// [F-units per m].
///
/// Its component along n is the circulation of F per unit area around a tiny loop with normal n
/// (Stokes' theorem). Work is path-independent exactly when curl F = 0 throughout a simply
/// connected region (removing a point keeps 3D space simply connected; removing a line does not).
[[nodiscard]] constexpr Vec3 curl(const Jacobian& J) {
    return {J.dy.z - J.dz.y, J.dz.x - J.dx.z, J.dx.y - J.dy.x};
}

/// Divergence from a Jacobian: div F = dFx/dx + dFy/dy + dFz/dz   [F-units per m].
///
/// The net outward flux of F per unit volume (divergence theorem). It is not a test for a
/// conservative force: F = -k r is conservative with div F = -3k, while the swirl (-y, x, 0)
/// has div F = 0 and is not conservative. It ties a field to its sources: PointGravity has
/// div F = 0 except at its centre; the softened version has
/// div F = -3 GMm eps^2 / (r^2 + eps^2)^(5/2).
[[nodiscard]] constexpr double divergence(const Jacobian& J) {
    return J.dx.x + J.dy.y + J.dz.z;
}

/// Frobenius norm of the Jacobian (root of the sum of squares of all nine entries)
/// [F-units per m]. Used to judge whether a curl is large relative to the field's own variation.
[[nodiscard]] inline double frobenius_norm(const Jacobian& J) {
    return std::sqrt(norm2(J.dx) + norm2(J.dy) + norm2(J.dz));
}

namespace detail {

/// r moved by s along one axis (0 = x, 1 = y, 2 = z).
[[nodiscard]] constexpr Vec3 shifted(Vec3 r, int axis, double s) {
    if (axis == 0) {
        r.x += s;
    } else if (axis == 1) {
        r.y += s;
    } else {
        r.z += s;
    }
    return r;
}

/// 5-point (4th-order) central difference along one axis:
///     f' ~ [8 (f(x+h) - f(x-h)) - (f(x+2h) - f(x-2h))] / (12 h).
///
/// Richardson extrapolation of the 2-point difference D(h) = [f(x+h) - f(x-h)] / (2h):
/// D(h) + [D(h) - D(2h)] / 3 cancels the h^2 error term, leaving O(h^4). Costs 4 evaluations of f.
/// Works for both double (gradient component) and Vec3 (Jacobian column) values.
template <class Field>
[[nodiscard]] auto central_difference(Field& f, const Vec3& r, int axis, double h) {
    const auto d1 = f(shifted(r, axis, h)) - f(shifted(r, axis, -h));
    const auto d2 = f(shifted(r, axis, 2.0 * h)) - f(shifted(r, axis, -2.0 * h));
    return (8.0 * d1 - d2) / (12.0 * h);
}

/// True if all three components are finite (not NaN, not +-infinity).
[[nodiscard]] inline bool is_finite(const Vec3& v) {
    return std::isfinite(v.x) && std::isfinite(v.y) && std::isfinite(v.z);
}

/// What the conservative-force classifier needs at one sample point.
struct JacobianSample {
    Jacobian J{};          // 5-point Jacobian [F-units per m]
    double error{0.0};     // 4th-difference estimate of the numerical noise in |curl| [F-units per m]
    double F_max{0.0};     // largest |F| among the 13 samples [F-units]
    bool finite{true};     // false if any of the 13 F values was NaN or infinite
};

/// The 5-point Jacobian (12 evaluations of F) plus F(r) itself and a numerical-noise estimate.
///
/// Along each axis the 4th difference F(x+2h) - 4F(x+h) + 6F(x) - 4F(x-h) + F(x-2h) is exactly
/// zero for any cubic, so what it measures is rounding noise or an unresolved singularity. A curl
/// smaller than that (divided by h) could be manufactured by the method itself, so the classifier
/// subtracts it.
///
/// @param F field Vec3(const Vec3&)
/// @param r sample point [m]
/// @param h step [m]
template <class VectorField>
[[nodiscard]] JacobianSample jacobian_with_error(VectorField& F, const Vec3& r, double h) {
    const Vec3 F0 = F(r);
    JacobianSample s;
    s.F_max = norm(F0);
    s.finite = is_finite(F0);
    Vec3* const column[3] = {&s.J.dx, &s.J.dy, &s.J.dz};
    for (int i = 0; i < 3; ++i) {
        const Vec3 p1 = F(shifted(r, i, h));
        const Vec3 m1 = F(shifted(r, i, -h));
        const Vec3 p2 = F(shifted(r, i, 2.0 * h));
        const Vec3 m2 = F(shifted(r, i, -2.0 * h));
        s.finite = s.finite && is_finite(p1) && is_finite(m1) && is_finite(p2) && is_finite(m2);
        *column[i] = (8.0 * (p1 - m1) - (p2 - m2)) / (12.0 * h);
        s.error += norm(p2 - 4.0 * p1 + 6.0 * F0 - 4.0 * m1 + m2) / h;
        s.F_max = std::max({s.F_max, norm(p1), norm(m1), norm(p2), norm(m2)});
    }
    return s;
}

/// A unit-free "how much does F really circulate here?":
///     max(0, |curl J| - error) / (frobenius_norm(J) + F_max / ell),
/// and 0 when the numerator is 0.
///
/// The denominator is the field's own scale (its derivatives plus |F|/ell), so the score does not
/// depend on the units or overall size of F. Conservative fields score ~1e-12 or less; a swirl of
/// relative strength delta scores about delta. The classifier flags scores above 1e-6.
///
/// @param s   sample from jacobian_with_error (should have s.finite == true)
/// @param ell the length over which F is expected to vary, ell = max(|r|, L) [m]
[[nodiscard]] inline double relative_curl(const JacobianSample& s, double ell) {
    const double excess = norm(curl(s.J)) - s.error;
    if (!(excess > 0.0)) return 0.0;  // also catches NaN: "no evidence of a curl"
    return excess / (frobenius_norm(s.J) + s.F_max / ell);
}

}  // namespace detail

/// Numerical gradient of a scalar field, grad U = (dU/dx, dU/dy, dU/dz), with an explicit step.
///
/// grad U points in the direction of fastest increase of U; F = -grad U is the conservative
/// force, pointing downhill. In spherical coordinates
/// grad U = r_hat dU/dr + theta_hat (1/r) dU/dtheta + phi_hat (1/(r sin theta)) dU/dphi, so a U
/// depending only on r gives a purely radial force. To see this, project the Cartesian result
/// onto r_hat = (sinθ cosφ, sinθ sinφ, cosθ), θ̂ = (cosθ cosφ, cosθ sinφ, −sinθ),
/// φ̂ = (−sinφ, cosφ, 0), using θ and φ from coords::to_spherical (as tests/test_fields.cpp does).
///
/// Pitfalls:
///  - Near a kink, e.g. U = |x| at x = 0, the stencil is wrong within 2h. At x = h it overshoots
///    the true slope by 7/6 (about 17%); for 0 <= x <= h it returns 7x/(6h), so 0 at the kink.
///  - Near a singularity, e.g. U = -GMm/r at r = 0, the relative error is about 4 (h/rho)^4 for
///    distance rho (measured for U = -1/rho: 1.7e-4 at 10h, 2e-6 at 30h, 1.7e-8 at 100h). Inside
///    about 2h the answer is meaningless; pass a smaller h.
///  - A multi-valued U, e.g. U = -atan2(y, x), has a jump on a cut; the gradient is right except
///    within 2h of it.
///
/// @param U scalar field double(const Vec3&) [J]
/// @param r point [m]
/// @param h finite-difference step [m]; see default_step()
/// @return grad U [J/m = N]
template <class ScalarField>
[[nodiscard]] Vec3 gradient(ScalarField&& U, const Vec3& r, double h) {
    static_assert(std::is_invocable_r_v<double, ScalarField&, const Vec3&>,
                  "gradient() needs a scalar field: a callable double U(const Vec3& r)");
    return {detail::central_difference(U, r, 0, h), detail::central_difference(U, r, 1, h),
            detail::central_difference(U, r, 2, h)};
}

/// gradient() with the default step h = default_step(r) (length scale 1 m).
/// For atomic-scale fields pass your own step: gradient(U, r, default_step(r, 1e-10)).
///
/// @param U scalar field double(const Vec3&) [J]
/// @param r point [m]
/// @return grad U [N]
template <class ScalarField>
[[nodiscard]] Vec3 gradient(ScalarField&& U, const Vec3& r) {
    return gradient(U, r, default_step(r));
}

/// Numerical Jacobian of a vector field (all nine first partials, 12 evaluations of F), with an
/// explicit step. Column layout: see Jacobian. For F = -grad U it is minus the Hessian of U.
/// Unreliable within 2h of a kink or singularity of F, as for gradient().
///
/// @param F vector field Vec3(const Vec3&) [N]
/// @param r point [m]
/// @param h finite-difference step [m]
/// @return J, with J.dx.y = dFy/dx etc. [N/m]
template <class VectorField>
[[nodiscard]] Jacobian jacobian(VectorField&& F, const Vec3& r, double h) {
    static_assert(std::is_invocable_r_v<Vec3, VectorField&, const Vec3&>,
                  "this needs a vector field: a callable Vec3 F(const Vec3& r). To use a Force "
                  "F(t, r, v), freeze t and v: [&](const Vec3& r) { return force(t, r, Vec3{}); }");
    return {detail::central_difference(F, r, 0, h), detail::central_difference(F, r, 1, h),
            detail::central_difference(F, r, 2, h)};
}

/// jacobian() with the default step h = default_step(r).
/// @param F vector field Vec3(const Vec3&) [N]
/// @param r point [m]
/// @return J [N/m]
template <class VectorField>
[[nodiscard]] Jacobian jacobian(VectorField&& F, const Vec3& r) {
    return jacobian(F, r, default_step(r));
}

/// Numerical curl of a vector field at a point, with an explicit step; see curl(const Jacobian&).
///
/// The numerical curl of a conservative field is not exactly zero, only ~1e-11 of the field's
/// variation, so compare it with the Jacobian rather than with 0. (Constant fields give exactly 0.)
///
/// @param F vector field Vec3(const Vec3&) [N]
/// @param r point [m]
/// @param h finite-difference step [m]
/// @return curl F [N/m]
template <class VectorField>
[[nodiscard]] Vec3 curl(VectorField&& F, const Vec3& r, double h) {
    return curl(jacobian(F, r, h));
}

/// curl() with the default step h = default_step(r).
/// @param F vector field Vec3(const Vec3&) [N]
/// @param r point [m]
/// @return curl F [N/m]
template <class VectorField>
[[nodiscard]] Vec3 curl(VectorField&& F, const Vec3& r) {
    return curl(jacobian(F, r, default_step(r)));
}

/// Numerical divergence of a vector field at a point, with an explicit step; see
/// divergence(const Jacobian&).
///
/// @param F vector field Vec3(const Vec3&) [N]
/// @param r point [m]
/// @param h finite-difference step [m]
/// @return div F [N/m]
template <class VectorField>
[[nodiscard]] double divergence(VectorField&& F, const Vec3& r, double h) {
    return divergence(jacobian(F, r, h));
}

/// divergence() with the default step h = default_step(r).
/// @param F vector field Vec3(const Vec3&) [N]
/// @param r point [m]
/// @return div F [N/m]
template <class VectorField>
[[nodiscard]] double divergence(VectorField&& F, const Vec3& r) {
    return divergence(jacobian(F, r, default_step(r)));
}

}  // namespace newton::fields
