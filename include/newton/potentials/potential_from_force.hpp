#pragma once
// Potential energy is defined up to an additive constant. Set U(r_ref) = U_ref,
// then subtract the work done by the force from r_ref to r.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include <newton/core/vec3.hpp>
#include <newton/fields/line_integral.hpp>
#include <newton/potentials/conservative.hpp>

namespace newton::potentials {

namespace detail {

/// The result of one recovered line integral: the work, and the scale
/// S = ∫|F||dr| of the path that produced it (NaN / infinity if none did).
struct PathWork {
    double value{std::numeric_limits<double>::quiet_NaN()};
    double scale{std::numeric_limits<double>::infinity()};
};

/// Clamps a point into a box, component by component.
[[nodiscard]] inline Vec3 clamp_to_box(const Vec3& p, const Box& b) {
    return {std::clamp(p.x, b.lo.x, b.hi.x), std::clamp(p.y, b.lo.y, b.hi.y), std::clamp(p.z, b.lo.z, b.hi.z)};
}

/// Integrate along a straight segment. If it fails near a singularity, try
/// up to four two-segment detours. If cancellation makes the straight path
/// unreliable, choose the converged path with the smallest ∫|F||dr|.
/// This requires path independence. Return NaN if all paths fail.
template <class VectorField>
[[nodiscard]] PathWork work_between_detailed(const VectorField& F, const Vec3& a, const Vec3& b,
                                             const std::optional<Box>& region = std::nullopt) {
    const fields::LineIntegral straight = fields::line_integral_detailed(F, a, b, 1e-12, 1e-14);
    const bool ill_conditioned = straight.converged && straight.scale > 1e3 * std::fabs(straight.value);
    if (straight.converged && !ill_conditioned) return {straight.value, straight.scale};

    PathWork best;
    if (straight.converged) best = {straight.value, straight.scale};
    const fields::detail::CircleFrame frame = fields::detail::circle_frame(normalized(b - a));
    const Vec3 sides[4] = {frame.u, frame.w, -frame.u, -frame.w};
    for (const Vec3& side : sides) {
        Vec3 p = 0.5 * (a + b) + (0.25 * norm(b - a)) * side;
        if (region) p = clamp_to_box(p, *region);
        const fields::LineIntegral first = fields::line_integral_detailed(F, a, p, 1e-12, 1e-14);
        const fields::LineIntegral second = fields::line_integral_detailed(F, p, b, 1e-12, 1e-14);
        if (first.converged && second.converged && first.scale + second.scale < best.scale) {
            best = {first.value + second.value, first.scale + second.scale};
            if (!ill_conditioned) break;  // a plain failure: the first good detour is enough
        }
    }
    return best;
}

/// ∫_a^b F·dr with recovery; NaN if no path converged. See work_between_detailed.
template <class VectorField>
[[nodiscard]] double work_between(const VectorField& F, const Vec3& a, const Vec3& b,
                                  const std::optional<Box>& region = std::nullopt) {
    return work_between_detailed(F, a, b, region).value;
}

}  // namespace detail

/// A potential energy defined by a line integral of a force from a reference point:
/// U(r, t) = U_ref - ∫_{r_ref}^{r} F(r', t, v = 0)·dr'.
///
/// U(t, r) holds t fixed during integration. U(r) uses t = 0.
/// Adding any c(t) leaves F unchanged. Here U(r_ref, t) = U_ref at every t.
/// Each call integrates the force. For static fields, passing a wrapper
/// U(r) to energy_balance() avoids extra integrations for ∂U/∂t.
template <class Force>
struct LineIntegralPotential {
    Force  force{};       // the force; any accepted shape (see conservative.hpp)
    Vec3   r_ref{};       // reference point: U(r_ref) = U_ref [m]
    double U_ref{0.0};    // [J]; for a time-dependent force, U(r_ref, t) = U_ref at every t (a gauge choice)
    /// find_potential() constrains detour waypoints to the tested box.
    std::optional<Box> region{};

    /// U(r, t) = U_ref - ∫_{r_ref}^{r} F(r', t, v=0)·dr'  [J]. NaN if no integration
    /// path converged.
    /// @param t time at which the force is frozen [s]
    /// @param r where to evaluate the potential [m]
    [[nodiscard]] double operator()(double t, const Vec3& r) const {
        static_assert(detail::shape_v<Force> != detail::Shape::None, "see detail::kShapeMessage");
        const auto f = detail::view_force(force);
        auto field = [&f, t](const Vec3& x) { return f(t, x, Vec3{}); };
        return U_ref - detail::work_between(field, r_ref, r, region);
    }

    /// U(r), evaluated at t = 0: the natural call for a static force.
    /// @param r where to evaluate the potential [m]
    [[nodiscard]] double operator()(const Vec3& r) const { return (*this)(0.0, r); }
};

/// Integrate a known path-independent force at fixed time. To test path
/// independence and validate the reference first, use find_potential().
///
/// The default U(0) = 0 gives mgy for uniform gravity and ½k|r|² for a spring
/// with zero rest length anchored at the origin. For unsoftened point gravity,
/// choose a reference away from the centre. To set U(∞) = 0, use
/// U_ref = -GM*m / norm(r_ref - center).
///
/// @param F     force, any accepted shape (copied)
/// @param r_ref reference point [m], where U = U_ref
/// @param U_ref the value of U at r_ref [J]: your choice of the arbitrary additive constant
template <class Force>
[[nodiscard]] LineIntegralPotential<Force> potential_from_force(Force F, const Vec3& r_ref = {},
                                                                double U_ref = 0.0) {
    static_assert(detail::shape_v<Force> != detail::Shape::None, "see detail::kShapeMessage");
    return LineIntegralPotential<Force>{std::move(F), r_ref, U_ref};
}

/// What find_potential() returns: the verdict, the potential, and where its zero is.
/// `U` is meaningful only if has_potential(); otherwise it is filled in but its values mean nothing.
template <class Force>
struct PotentialResult {
    ConservativeReport report{};
    LineIntegralPotential<Force> U{};   // meaningful only when has_potential()
    Vec3 r_ref_used{};                  // where U = U_ref actually is [m]
    bool reference_ok{false};           // r_ref_used is inside the box and passed the corner checks
    bool reference_moved{false};        // true if the default reference was singular and an alternative was picked
    const char* note{""};               // why reference_ok is false, if the verdict allowed a potential

    /// Both the force and the reference passed the numerical checks.
    [[nodiscard]] bool has_potential() const { return report.has_potential() && reference_ok; }
};

namespace detail {

/// The 8 corners of a box, in the order (lo/hi) with x fastest.
[[nodiscard]] inline std::vector<Vec3> box_corners(const Box& b) {
    std::vector<Vec3> c;
    c.reserve(8);
    for (int j = 0; j < 8; ++j) {
        c.push_back({(j & 1) ? b.hi.x : b.lo.x, (j & 2) ? b.hi.y : b.lo.y, (j & 4) ? b.hi.z : b.lo.z});
    }
    return c;
}

[[nodiscard]] inline bool inside_box(const Vec3& p, const Box& b) {
    return b.lo.x <= p.x && p.x <= b.hi.x && b.lo.y <= p.y && p.y <= b.hi.y && b.lo.z <= p.z && p.z <= b.hi.z;
}

/// Route the second path away from the symmetry axes, where errors
/// from a numerical gradient near a singularity can cancel.
[[nodiscard]] inline Vec3 check_waypoint(const Vec3& ref, const Vec3& corner, const Box& b) {
    const Vec3 d = corner - ref;
    const Vec3 g1 = normalized(Vec3{0.37, 0.61, 0.70});
    const Vec3 g2 = normalized(Vec3{0.81, -0.29, 0.52});
    Vec3 n = cross(d, g1);
    if (norm(n) < 1e-3 * norm(d)) n = cross(d, g2);  // d nearly parallel to g1: use the second vector
    return clamp_to_box(ref + 0.5 * d + (0.3 * norm(d)) * normalized(n), b);
}

/// At each sampled time, compare two paths from the reference to each
/// corner. A finite force at the reference can still give divergent work.
template <class Force>
[[nodiscard]] bool reference_is_valid(const Force& F, const Vec3& ref, const std::vector<double>& times,
                                      const std::vector<Vec3>& corners, const Box& box) {
    const auto f = view_force(F);
    const std::optional<Box> region = box;
    for (const double t : times) {
        auto field = [&f, t](const Vec3& x) { return f(t, x, Vec3{}); };
        for (const Vec3& corner : corners) {
            if (norm(corner - ref) == 0.0) continue;  // the work from a point to itself is 0
            const PathWork straight = work_between_detailed(field, ref, corner, region);
            if (!std::isfinite(straight.value)) return false;
            const Vec3 w = check_waypoint(ref, corner, box);
            const fields::LineIntegral first = fields::line_integral_detailed(field, ref, w, 1e-12, 1e-14);
            const fields::LineIntegral second = fields::line_integral_detailed(field, w, corner, 1e-12, 1e-14);
            if (!first.converged || !second.converged) return false;
            const double detour = first.value + second.value;
            const double scale = std::max(straight.scale, first.scale + second.scale);
            if (!(std::fabs(straight.value - detour) <= 1e-9 * scale)) return false;
        }
    }
    return true;
}

}  // namespace detail

/// Test the force and its reference before building U. Check has_potential()
/// before evaluating U, and stay within the sampled region and time window.
///
/// The default reference is the origin if inside the box, otherwise its centre.
/// If that fails the corner checks, try points toward the corners. The result
/// records the actual reference in r_ref_used. An explicit reference stays
/// fixed, and note explains any validation failure.
///
/// @param F      force, any accepted shape (copied into the result)
/// @param opt    region [m], time window [s], tolerances (see CheckOptions)
/// @param r_ref  reference point [m], inside the box; empty = choose automatically
/// @param U_ref  value of U at the reference point [J]
template <class Force>
[[nodiscard]] PotentialResult<Force> find_potential(Force F, const CheckOptions& opt = {},
                                                    std::optional<Vec3> r_ref = std::nullopt,
                                                    double U_ref = 0.0) {
    static_assert(detail::shape_v<Force> != detail::Shape::None, "see detail::kShapeMessage");
    const ConservativeReport report = check_conservative(F, opt);

    const bool caller_chose = r_ref.has_value();
    const Box box = opt.region;
    const bool origin_in_box = detail::inside_box(Vec3{}, box);
    const Vec3 ref = r_ref.value_or(origin_in_box ? Vec3{} : 0.5 * (box.lo + box.hi));

    bool ok = false;
    bool moved = false;
    const char* note = "";
    Vec3 used = ref;
    if (report.has_potential()) {
        if (!detail::inside_box(ref, box)) {
            note = "the reference point is outside the tested box";
        } else {
            // t_min always, then every golden-ratio slice for a time-dependent force.
            std::vector<double> times{opt.t_min};
            if (report.depends_on_time) {
                const std::vector<double> slices = detail::slice_times(opt, true);
                times.insert(times.end(), slices.begin(), slices.end());
            }
            const std::vector<Vec3> corners = detail::box_corners(box);
            ok = detail::reference_is_valid(F, ref, times, corners, box);
            if (!ok && !caller_chose) {
                std::vector<Vec3> candidates;
                for (const Vec3& corner : corners) candidates.push_back(ref + 0.5 * (corner - ref));
                // The same points, nudged by a generic vector: paths from a half-corner to the opposite
                // corner all run through `ref`, which is the very point that just failed.
                const Vec3 nudge = (0.2 * detail::box_length_scale(box)) * normalized(Vec3{0.37, 0.61, 0.70});
                for (const Vec3& corner : corners) {
                    candidates.push_back(detail::clamp_to_box(ref + 0.5 * (corner - ref) + nudge, box));
                }
                for (const Vec3& candidate : candidates) {
                    if (detail::reference_is_valid(F, candidate, times, corners, box)) {
                        used = candidate;
                        ok = true;
                        moved = true;
                        break;
                    }
                }
            }
            if (!ok) {
                note = caller_chose ? "an integral from the chosen reference point to a corner of the box "
                                      "failed or depends on the path (a singularity on the way)"
                                    : "no usable reference point was found in the box";
            }
        }
    }
    LineIntegralPotential<Force> U{std::move(F), used, U_ref, box};
    return PotentialResult<Force>{report, std::move(U), used, ok, moved, note};
}

/// describe() for a PotentialResult: the verdict, then what happened to the reference point.
///
/// @param r a result from find_potential
template <class Force>
[[nodiscard]] std::string describe(const PotentialResult<Force>& r) {
    std::string s = describe(r.report);
    if (!r.report.has_potential()) return s;
    char buf[480];
    if (r.reference_ok && r.reference_moved) {
        std::snprintf(buf, sizeof buf,
                      " The default reference point was singular (or inside the unreliable core of a "
                      "numerical derivative), so U = U_ref was moved to (%.4g, %.4g, %.4g) m.",
                      r.r_ref_used.x, r.r_ref_used.y, r.r_ref_used.z);
        s += buf;
    } else if (!r.reference_ok) {
        std::snprintf(buf, sizeof buf,
                      " But the reference point (%.4g, %.4g, %.4g) m is not usable: %s, so U is not "
                      "trustworthy. Choose a regular reference point inside the box.",
                      r.r_ref_used.x, r.r_ref_used.y, r.r_ref_used.z,
                      (r.note != nullptr && r.note[0] != '\0') ? r.note : "validation failed");
        s += buf;
    }
    return s;
}

}  // namespace newton::potentials
