#pragma once
// Compute F = -∇U with five-point central differences in position.
// For a time-dependent potential, hold t fixed when taking the gradient.

#include <type_traits>
#include <utility>

#include <newton/core/vec3.hpp>
#include <newton/fields/derivatives.hpp>

namespace newton::potentials {

/// The stencil samples U up to 2h from r. Keep it clear of jumps, kinks
/// and singularities. Set length_scale to the width of the potential well
/// and center to its location so the step resolves the local variation.
template <class PotentialFn>
struct GradientForce {
    PotentialFn U{};           // U(r) or U(t, r) [J]
    double length_scale{1.0};  // minimum scale for the difference step [m]
    Vec3 center{};             // origin for computing the scale [m]

    /// F(t, r, v) = -∇U at (r, t) [N]. The velocity is ignored: a potential force cannot depend on it.
    /// @param t time [s]; used only if U depends on t
    /// @param r position [m]
    [[nodiscard]] Vec3 operator()(double t, const Vec3& r, const Vec3& /*v*/) const {
        constexpr bool time_dependent = std::is_invocable_r_v<double, const PotentialFn&, double, const Vec3&>;
        constexpr bool static_potential = std::is_invocable_r_v<double, const PotentialFn&, const Vec3&>;
        static_assert(time_dependent || static_potential,
                      "force_from_potential() needs a potential energy: a callable double U(const Vec3& r) "
                      "or double U(double t, const Vec3& r), callable on a const object");
        const double h = fields::default_step(r - center, length_scale);
        if constexpr (time_dependent) {
            auto frozen = [this, t](const Vec3& x) { return U(t, x); };
            return -fields::gradient(frozen, r, h);
        } else {
            (void)t;  // a static potential has no time to freeze
            auto field = [this](const Vec3& x) { return U(x); };
            return -fields::gradient(field, r, h);
        }
    }
};

/// Return a force callable for simulate(). For a smooth static U the
/// analytical force has zero curl, up to numerical error in the approximation.
/// @param U            potential energy U(r) or U(t, r) [J], copied
/// @param length_scale smallest distance over which U changes appreciably [m]; default 1 m
/// @param center       where U's structure is centred [m] (the nucleus of a central potential); the
///                     finite-difference step is 1e-4·max(|r - center|, length_scale). Default: the origin.
template <class PotentialFn>
[[nodiscard]] GradientForce<PotentialFn> force_from_potential(PotentialFn U, double length_scale = 1.0,
                                                              const Vec3& center = {}) {
    return GradientForce<PotentialFn>{std::move(U), length_scale, center};
}

}  // namespace newton::potentials
