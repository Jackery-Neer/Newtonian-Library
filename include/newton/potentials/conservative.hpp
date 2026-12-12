#pragma once
// A conservative force depends only on position and does the same work along
// every path between two points. Then F = -∇U and T + U is conserved.
// For a smooth field on a simply connected region, zero curl implies path
// independence. Closed loops also test for circulation around singularities.
// If a potential depends explicitly on time, d(T + U)/dt = ∂U/∂t.
//
// Accepted force shapes, checked in this order:
//     Vec3 F(double t, const Vec3& r, const Vec3& v)   the library's Force
//     Vec3 F(double t, const Vec3& r)                  a time-dependent field
//     Vec3 F(const Vec3& r)                            a static field

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <random>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include <newton/core/vec3.hpp>
#include <newton/fields/derivatives.hpp>
#include <newton/fields/line_integral.hpp>

namespace newton::potentials {

// Options and result types

/// Region of space to test [m]. The default is the cube [-1, 1]³.
struct Box {
    Vec3 lo{-1.0, -1.0, -1.0};  // corner with the smallest x, y, z [m]
    Vec3 hi{1.0, 1.0, 1.0};     // corner with the largest x, y, z [m]
};

/// Sampling options for check_conservative(), find_potential() and probe_dependence().
struct CheckOptions {
    Box    region{};      // finite, with positive extent along each axis
    double t_min{0.0};    // start of the time window [s]
    double t_max{10.0};   // end of the time window [s]
    double v_max{10.0};   // probe each velocity component in [-v_max, v_max] [m/s] and at rest
    int    dependence_samples{64};  // pairs of times and velocities
    int    curl_samples{256};       // points per time slice
    int    time_slices{5};          // static fields use only t_min
    int    loop_grid_levels{4};     // use the first 1–4 grid sizes from {1, 2, 3, 5}
    double curl_tol{1e-6};          // relative curl threshold for a candidate
    double loop_tol{1e-8};          // threshold on |∮F·dr| / ∮|F||dr|
    std::uint64_t seed{20261124};   // reproducible sample points
};

/// What changing t or v did to F. See probe_dependence().
struct Dependence {
    bool on_time{false};      // F(t1, r, v) != F(t2, r, v) for some r, v
    bool on_velocity{false};  // F(t, r, v1) != F(t, r, v2) for some t, r
};

/// Numerical evidence within the requested region and time window.
enum class Verdict {
    Conservative,            // consistent with a static U(r)
    TimeDependentPotential,  // consistent with U(t, r) at each sampled time
    VelocityDependent,       // the full force cannot be represented as -∇U(t, r)
    NonzeroCurl,             // local curl confirmed by a second step size and a loop
    PathDependent,           // closed loop with nonzero work despite no confirmed curl
    Inconclusive,            // invalid options or insufficient usable samples
};

/// Sign of the power delivered by F_v = F(t, r, v) - F(t, r, 0) at usable probes.
/// The full force can do different work, e.g. drag in a moving fluid.
enum class VelocityPower {
    NotApplicable,  // no velocity dependence detected
    NoWork,         // F_v perpendicular to v
    Dissipative,    // F_v·v < 0
    Feeding,        // F_v·v > 0
    Mixed,          // more than one of these behaviours
    Unknown,        // F_v too small or non-finite
};

/// Verdict and the measurements behind it.
struct ConservativeReport {
    Verdict       verdict{Verdict::Inconclusive};
    VelocityPower velocity_power{VelocityPower::NotApplicable};
    bool   depends_on_time{false};
    bool   depends_on_velocity{false};
    /// Largest relative curl excluding unconfirmed candidates. The search
    /// stops at the first confirmed curl, or reports zero if none was measured.
    double max_relative_curl{0.0};
    Vec3   worst_curl_point{};   // [m] where max_relative_curl occurred
    double worst_curl_time{0.0}; // [s] the frozen time of that sample
    /// Worst |∮F·dr| / ∮|F||dr| over the loops that converged [dimensionless].
    double max_loop_ratio{0.0};
    Vec3   worst_loop_center{};   // [m] centre of the loop with the worst ratio: where to look for a hole
    double worst_loop_time{0.0};  // [s] the frozen time of that loop
    int    samples_tested{0};    // curl samples evaluated (all slices)
    int    skipped_samples{0};   // curl or probe samples skipped: a non-finite force value (a singularity)
    int    unconfirmed_curl_candidates{0};  // samples above curl_tol that failed a confirmation check
    int    loops_tested{0};
    int    loops_skipped{0};     // loop integrals that did not converge: inconclusive, never a failure
    const char* note{""};        // why the verdict is Inconclusive (a string literal); empty otherwise

    /// The samples support a static or time-dependent potential.
    [[nodiscard]] bool has_potential() const {
        return verdict == Verdict::Conservative || verdict == Verdict::TimeDependentPotential;
    }
    /// The samples support a time-independent potential.
    [[nodiscard]] bool is_conservative() const { return verdict == Verdict::Conservative; }
};

/// Short name of a verdict, e.g. "conservative".
[[nodiscard]] inline const char* to_string(Verdict v) {
    switch (v) {
        case Verdict::Conservative:           return "conservative";
        case Verdict::TimeDependentPotential: return "time-dependent potential";
        case Verdict::VelocityDependent:      return "velocity-dependent";
        case Verdict::NonzeroCurl:            return "nonzero curl";
        case Verdict::PathDependent:          return "path-dependent";
        case Verdict::Inconclusive:           return "inconclusive";
    }
    return "unknown";
}

/// Short name of a velocity-power label, e.g. "dissipative".
[[nodiscard]] inline const char* to_string(VelocityPower p) {
    switch (p) {
        case VelocityPower::NotApplicable: return "not applicable";
        case VelocityPower::NoWork:        return "no work";
        case VelocityPower::Dissipative:   return "dissipative";
        case VelocityPower::Feeding:       return "feeding";
        case VelocityPower::Mixed:         return "mixed";
        case VelocityPower::Unknown:       return "unknown";
    }
    return "unknown";
}

/// Explain a verdict using the sampled curl, circulation or velocity dependence.
[[nodiscard]] inline std::string describe(const ConservativeReport& r) {
    char buf[480];
    std::string s;
    switch (r.verdict) {
        case Verdict::Conservative:
            std::snprintf(buf, sizeof buf,
                          "The samples support a conservative force with constant T + U. "
                          "Worst relative curl %.2g over %d samples, worst loop ratio %.2g over %d loops.",
                          r.max_relative_curl, r.samples_tested, r.max_loop_ratio,
                          r.loops_tested - r.loops_skipped);
            s = buf;
            break;
        case Verdict::TimeDependentPotential:
            std::snprintf(buf, sizeof buf,
                          "The samples support a time-dependent potential with F = -grad U. "
                          "Energy changes at dE/dt = partial U/partial t. Worst relative curl %.2g.",
                          r.max_relative_curl);
            s = buf;
            break;
        case Verdict::VelocityDependent:
            s = "F depends on v, so a potential U(t, r) alone cannot describe it. "
                "Its velocity-dependent part F_v = F(v) - F(0)";
            switch (r.velocity_power) {
                case VelocityPower::NoWork:
                    s += " is perpendicular to v. It does no work and never changes the kinetic energy.";
                    break;
                case VelocityPower::Dissipative:
                    s += " opposes v (like drag or friction), removing energy at the rate -F_v.v.";
                    break;
                case VelocityPower::Feeding:
                    s += " has a positive component along v (like negative damping), so it supplies energy at the "
                         "rate F_v.v.";
                    break;
                case VelocityPower::Mixed:
                    s += " delivers power with different signs or zero at different samples.";
                    break;
                case VelocityPower::Unknown:
                case VelocityPower::NotApplicable:
                    s += " was too small or non-finite, so its effect on energy is uncertain.";
                    break;
            }
            s += " This excludes forces at rest, such as the push of a steady wind.";
            break;
        case Verdict::NonzeroCurl:
            std::snprintf(buf, sizeof buf,
                          "not conservative: curl F is nonzero at (%.4g, %.4g, %.4g) m [t = %.4g s] "
                          "(relative curl %.2g), so the work depends on the path (Taylor sec. 4.4).",
                          r.worst_curl_point.x, r.worst_curl_point.y, r.worst_curl_point.z,
                          r.depends_on_time ? r.worst_curl_time : 0.0, r.max_relative_curl);
            s = buf;
            if (!r.depends_on_time) {  // a static field has no time to report
                const std::size_t k = s.find(" [t = ");
                const std::size_t e = s.find("s]", k);
                if (k != std::string::npos && e != std::string::npos) s.erase(k, e + 2 - k);
            }
            break;
        case Verdict::PathDependent:
            std::snprintf(buf, sizeof buf,
                          "not conservative in this region: curl F ~ 0 at every sample, yet a closed "
                          "loop does nonzero work (ratio %.2g, loop centred at (%.4g, %.4g, %.4g) m). "
                          "F may be singular on a line or its curl may be too weak or too concentrated "
                          "for point samples to detect.",
                          r.max_loop_ratio, r.worst_loop_center.x, r.worst_loop_center.y,
                          r.worst_loop_center.z);
            s = buf;
            break;
        case Verdict::Inconclusive:
            std::snprintf(buf, sizeof buf,
                          "no verdict: %s (%d samples skipped, %d of %d loops skipped).",
                          (r.note != nullptr && r.note[0] != '\0')
                              ? r.note
                              : "F was not finite at too many sample points, or an integral did not converge",
                          r.skipped_samples, r.loops_skipped, r.loops_tested);
            s = buf;
            break;
    }
    return s;
}

// Implementation details

namespace detail {

/// Which signature a force callable has. See shape_v.
enum class Shape { None, StaticField, TimeField, Force };

/// Compile-time detection of the callable's shape. `const F&` is tested because the classifier
/// only calls the force through a const reference: a `mutable` force would break the "same
/// input, same output" premise.
template <class F>
inline constexpr Shape shape_v =
    std::is_invocable_r_v<Vec3, const F&, double, const Vec3&, const Vec3&> ? Shape::Force
    : std::is_invocable_r_v<Vec3, const F&, double, const Vec3&>            ? Shape::TimeField
    : std::is_invocable_r_v<Vec3, const F&, const Vec3&>                    ? Shape::StaticField
                                                                            : Shape::None;

inline constexpr const char* kShapeMessage =
    "this needs a force callable as Vec3 F(double t, const Vec3& r, const Vec3& v) (the library's "
    "Force), or Vec3 F(double t, const Vec3& r) (a time-dependent field), or Vec3 F(const Vec3& r) "
    "(a static field), and it must be callable on a const object (no `mutable` lambdas)";

/// Wraps a force of any accepted shape as the 3-argument Force concept
/// (t, r, v), ignoring the arguments the original does not take. `F` is either a value type
/// (the wrapper owns a copy: see as_force) or a const reference type (the wrapper must not
/// outlive the caller's force: see view_force).
template <class F>
struct AsForce {
    F f;
    [[nodiscard]] Vec3 operator()([[maybe_unused]] double t, const Vec3& r,
                                  [[maybe_unused]] const Vec3& v) const {
        constexpr Shape s = shape_v<std::remove_cv_t<std::remove_reference_t<F>>>;
        static_assert(s != Shape::None, "see detail::kShapeMessage");
        if constexpr (s == Shape::Force) {
            return f(t, r, v);
        } else if constexpr (s == Shape::TimeField) {
            return f(t, r);
        } else {
            return f(r);
        }
    }
};

/// An owning wrapper: a copy of `f` adapted to (t, r, v). Used for the
/// callables the split helpers return, which must keep their force alive.
template <class F>
[[nodiscard]] AsForce<F> as_force(F f) {
    return AsForce<F>{std::move(f)};
}

/// A non-owning wrapper around the caller's force; free to construct.
template <class F>
[[nodiscard]] AsForce<const F&> view_force(const F& f) {
    return AsForce<const F&>{f};
}

/// The deterministic random source: std::mt19937_64's output is fully specified by the standard,
/// so it is identical on every compiler; the conversion to doubles is ours for the same reason.
class Rng {
public:
    explicit Rng(std::uint64_t seed) : engine_(seed) {}

    /// Uniform in [0, 1): the top 53 bits of a 64-bit draw times 2^-53 (a double has 53
    /// significant bits, so every value is hit exactly once).
    [[nodiscard]] double uniform() { return static_cast<double>(engine_() >> 11) * 0x1.0p-53; }
    [[nodiscard]] double uniform(double a, double b) { return a + (b - a) * uniform(); }
    [[nodiscard]] Vec3 in_box(const Box& b) {
        const double x = uniform(b.lo.x, b.hi.x);
        const double y = uniform(b.lo.y, b.hi.y);
        const double z = uniform(b.lo.z, b.hi.z);
        return {x, y, z};
    }
    [[nodiscard]] Vec3 in_cube(double half_side) {
        const double x = uniform(-half_side, half_side);
        const double y = uniform(-half_side, half_side);
        const double z = uniform(-half_side, half_side);
        return {x, y, z};
    }

private:
    std::mt19937_64 engine_;
};

/// The golden-ratio conjugate, (sqrt(5) - 1)/2. See slice_times().
inline constexpr double kGoldenConjugate = 0.6180339887498949;

/// The instants at which F is frozen and tested: one at t_min for a force that does not depend
/// on time, otherwise K golden-ratio offsets
///     t_k = t_min + (k + 0.618...)/K · (t_max - t_min),  k = 0..K-1.
///
/// The induced swirl sin(t)(-y, x, 0) has curl 2 sin(t) ẑ, exactly zero at t = 0, π, 2π, ...,
/// so a test at "nice" round instants would call it conservative. An irrational offset inside
/// each sub-window never lands on such an instant.
[[nodiscard]] inline std::vector<double> slice_times(const CheckOptions& opt, bool time_dependent) {
    if (!time_dependent) return {opt.t_min};
    const int K = std::max(opt.time_slices, 1);
    std::vector<double> t;
    t.reserve(static_cast<std::size_t>(K));
    for (int k = 0; k < K; ++k) {
        t.push_back(opt.t_min + (static_cast<double>(k) + kGoldenConjugate) / static_cast<double>(K) *
                                    (opt.t_max - opt.t_min));
    }
    return t;
}

/// The length scale L of a box: half its largest side [m] (1 m if the box is degenerate).
[[nodiscard]] inline double box_length_scale(const Box& b) {
    const double side = std::max({b.hi.x - b.lo.x, b.hi.y - b.lo.y, b.hi.z - b.lo.z});
    return side > 0.0 ? 0.5 * side : 1.0;
}

/// Component `axis` (0 = x, 1 = y, 2 = z) of a vector, as a reference.
[[nodiscard]] inline double& component(Vec3& v, int axis) {
    return axis == 0 ? v.x : (axis == 1 ? v.y : v.z);
}
[[nodiscard]] inline double component(const Vec3& v, int axis) {
    return axis == 0 ? v.x : (axis == 1 ? v.y : v.z);
}

/// The loop-grid sizes: g×g cells per plane. Pairwise coprime, so a singular
/// line cannot lie on the cell edges of every grid at once.
inline constexpr int kLoopGridSizes[4] = {1, 2, 3, 5};

/// ∮F·dr around one rectangular cell of a plane, counterclockwise about +axis a: the plane is
/// x_a = mid_a + offset, the cell is [i0, i1] × [j0, j1] in the in-plane coordinates (i, j),
/// with (a, i, j) a cyclic permutation of (x, y, z) so that (i-direction) × (j-direction) = +a.
///
/// The four sides are integrated separately; values and scales (S = ∫|F||dr|) add, and the loop
/// is `converged` only if every side is (a side touching a singularity or a non-finite F makes
/// the loop inconclusive: skipped, never evidence).
template <class VectorField>
[[nodiscard]] fields::LineIntegral cell_circulation(VectorField& field, const Vec3& mid, int a, int i, int j,
                                                    double offset, double i0, double i1, double j0, double j1,
                                                    double scale_tol) {
    auto corner = [&](double ci, double cj) {
        Vec3 p = mid;
        component(p, a) += offset;
        component(p, i) = ci;
        component(p, j) = cj;
        return p;
    };
    const Vec3 c[4] = {corner(i0, j0), corner(i1, j0), corner(i1, j1), corner(i0, j1)};
    fields::LineIntegral total;
    total.converged = true;
    for (int k = 0; k < 4; ++k) {
        const fields::LineIntegral side = fields::line_integral_detailed(field, c[k], c[(k + 1) % 4], 1e-12, scale_tol);
        total.value += side.value;
        total.error += side.error;
        total.scale += side.scale;
        total.evaluations += side.evaluations;
        total.converged = total.converged && side.converged;
    }
    return total;
}

/// What the dependence probe found.
struct ProbeResult {
    Dependence    dep{};
    VelocityPower power{VelocityPower::NotApplicable};  // meaningful if dep.on_velocity
    int           samples{0};  // probe samples attempted (0 for a position-only signature)
    int           skipped{0};  // samples whose base force value was not finite
};

/// A cosine near zero indicates no work. Subtracting F(0) from F(v) can
/// hide a small F_v, so skip samples whose relative error exceeds this tolerance.
inline constexpr double kCosineTol = 1e-9;
inline constexpr double kEps = 2.220446049250313e-16;  // double precision machine epsilon

/// At fixed position, vary time and velocity separately. Estimate the sign
/// of the power using the cosine of the angle between F_v and v.
template <class AdaptedForce>
[[nodiscard]] ProbeResult run_probe(const AdaptedForce& F, Shape shape, const CheckOptions& opt, Rng& rng) {
    ProbeResult out;
    if (shape == Shape::StaticField) return out;  // position-only by signature: nothing to probe
    const bool can_depend_on_v = (shape == Shape::Force);
    int cosines = 0;
    int perpendicular = 0;
    int opposing = 0;
    int aiding = 0;
    for (int i = 0; i < opt.dependence_samples; ++i) {
        // Draw every random number first, in a fixed order, so the stream does not depend on F.
        const Vec3 r = rng.in_box(opt.region);
        const double t1 = rng.uniform(opt.t_min, opt.t_max);
        const double t2 = rng.uniform(opt.t_min, opt.t_max);
        const Vec3 va = rng.in_cube(opt.v_max);
        const Vec3 vb = rng.in_cube(opt.v_max);
        ++out.samples;
        const Vec3 base = F(t1, r, va);
        if (!fields::detail::is_finite(base)) {
            ++out.skipped;
            continue;
        }
        const Vec3 later = F(t2, r, va);
        if (fields::detail::is_finite(later) && later != base) out.dep.on_time = true;
        if (!can_depend_on_v) continue;

        const Vec3 at_rest = F(t1, r, Vec3{});
        if (fields::detail::is_finite(at_rest)) {
            if (at_rest != base) out.dep.on_velocity = true;
            const Vec3 fv = base - at_rest;
            const double fv_size = norm(fv);
            const double noise = 2.0 * kEps * std::max(norm(base), norm(at_rest));
            if (norm(va) > 0.0 && fv_size > 0.0 && noise < kCosineTol * fv_size) {
                const double c = dot(va, fv) / (norm(va) * fv_size);
                ++cosines;
                if (std::fabs(c) <= kCosineTol) {
                    ++perpendicular;
                } else if (c < 0.0) {
                    ++opposing;
                } else {
                    ++aiding;
                }
            }
        }
        if (i % 2 == 0) {
            const Vec3 other = F(t1, r, vb);
            if (fields::detail::is_finite(other) && other != base) out.dep.on_velocity = true;
        }
    }
    if (out.dep.on_velocity) {
        if (cosines == 0) {
            out.power = VelocityPower::Unknown;  // dependence proven, but no usable angle
        } else if (perpendicular == cosines) {
            out.power = VelocityPower::NoWork;
        } else if (opposing == cosines) {
            out.power = VelocityPower::Dissipative;
        } else if (aiding == cosines) {
            out.power = VelocityPower::Feeding;
        } else {
            out.power = VelocityPower::Mixed;  // both signs genuinely occur
        }
    }
    return out;
}

}  // namespace detail

// The probe

/// Compare finite force values at fixed position while varying t or v alone.
/// A change establishes dependence. A finite sample can miss a threshold.
/// @param F   force, any accepted shape (see the top of this file)
/// @param opt region [m], time window [s], v_max [m/s], seed, sample count
template <class Force>
[[nodiscard]] Dependence probe_dependence(const Force& F, const CheckOptions& opt = {}) {
    static_assert(detail::shape_v<Force> != detail::Shape::None, "see detail::kShapeMessage");
    detail::Rng rng(opt.seed);
    return detail::run_probe(detail::view_force(F), detail::shape_v<Force>, opt, rng).dep;
}

// The classifier

/// Test velocity and time dependence, then check path independence at fixed times.
/// A candidate curl must persist at half the difference step and agree with the
/// circulation per unit area of a small circle. Rectangular loops in parallel
/// planes also detect circulation around singular lines, even where curl vanishes.
///
/// The verdict applies to the samples. Narrow features, a large background force,
/// noise or changes between time slices can hide dependence. Invalid options
/// and insufficient finite samples can produce Inconclusive.
/// @param F   force, any accepted shape
/// @param opt region [m], time window [s], tolerances, sample counts, seed
template <class Force>
[[nodiscard]] ConservativeReport check_conservative(const Force& F, const CheckOptions& opt = {}) {
    constexpr detail::Shape shape = detail::shape_v<Force>;
    static_assert(shape != detail::Shape::None, "see detail::kShapeMessage");
    const auto force = detail::view_force(F);
    detail::Rng rng(opt.seed);
    ConservativeReport rep;

    // Step 0: the region and configuration must support a real check
    const Vec3 lo = opt.region.lo;
    const Vec3 hi = opt.region.hi;
    if (!(fields::detail::is_finite(lo) && fields::detail::is_finite(hi) && hi.x > lo.x && hi.y > lo.y &&
          hi.z > lo.z)) {
        rep.verdict = Verdict::Inconclusive;
        rep.note = "the region is degenerate (flat, inverted or not finite), so no volume was tested";
        return rep;
    }
    const bool bad_window = !(std::isfinite(opt.t_min) && std::isfinite(opt.t_max) && opt.t_max >= opt.t_min);
    const bool bad_counts = opt.curl_samples <= 0 || opt.time_slices <= 0 ||
                            opt.loop_grid_levels < 1 || opt.loop_grid_levels > 4;
    const bool needs_dependence_probe = shape != detail::Shape::StaticField;
    const bool bad_probe = needs_dependence_probe && opt.dependence_samples <= 0;
    const bool bad_velocity_range = shape == detail::Shape::Force &&
                                    !(std::isfinite(opt.v_max) && opt.v_max > 0.0);
    const bool bad_tolerances = !(std::isfinite(opt.curl_tol) && opt.curl_tol > 0.0 &&
                                  std::isfinite(opt.loop_tol) && opt.loop_tol > 0.0);
    if (bad_window || bad_counts || bad_probe || bad_velocity_range || bad_tolerances) {
        rep.verdict = Verdict::Inconclusive;
        rep.note = "check options disable required evidence or contain an invalid range or tolerance";
        return rep;
    }

    // Step 1: probe v (and t)
    const detail::ProbeResult probe = detail::run_probe(force, shape, opt, rng);
    rep.depends_on_time = probe.dep.on_time;
    rep.depends_on_velocity = probe.dep.on_velocity;
    rep.skipped_samples = probe.skipped;
    if (probe.dep.on_velocity) {
        rep.verdict = Verdict::VelocityDependent;
        rep.velocity_power = probe.power;
        return rep;
    }
    if (probe.samples > 0 && probe.skipped == probe.samples) {
        rep.verdict = Verdict::Inconclusive;  // we never saw a finite force value
        rep.note = "F was not finite at any probe sample";
        return rep;
    }

    // The same sample points are used in every time slice.
    const double L = detail::box_length_scale(opt.region);
    const Vec3 mid = 0.5 * (lo + hi);
    const Vec3 half = 0.5 * (hi - lo);
    std::vector<Vec3> points;
    points.reserve(static_cast<std::size_t>(std::max(opt.curl_samples, 0)));
    for (int i = 0; i < opt.curl_samples; ++i) points.push_back(rng.in_box(opt.region));
    const std::vector<double> times = detail::slice_times(opt, rep.depends_on_time);

    // Step 2: curl at the samples
    bool too_many_curl_skips = false;
    for (const double t : times) {
        // Freeze t, and v = 0, to get a plain field; the callables below take it by reference.
        auto field = [&force, t](const Vec3& r) { return force(t, r, Vec3{}); };
        int skipped_in_slice = 0;
        for (const Vec3& r : points) {
            const double ell = std::max(norm(r - mid), L);  // distance from the BOX centre, not the origin
            const double h = 1e-4 * ell;
            const fields::detail::JacobianSample s = fields::detail::jacobian_with_error(field, r, h);
            if (!s.finite) {
                ++rep.skipped_samples;
                ++skipped_in_slice;
                continue;
            }
            ++rep.samples_tested;
            const double rel = fields::detail::relative_curl(s, ell);
            if (rel > opt.curl_tol) {
                // Candidate. Confirmation (a): recompute at h/2. Compare curls, not scores.
                const fields::detail::JacobianSample s2 = fields::detail::jacobian_with_error(field, r, 0.5 * h);
                const Vec3 c1 = fields::curl(s.J);
                const Vec3 c2 = fields::curl(s2.J);
                bool confirmed = s2.finite && norm(c2 - c1) <= 0.1 * norm(c1);
                if (confirmed) {
                    // Confirmation (b): Stokes. The circulation around a small circle centred here,
                    // normal along the curl, must be |curl|·πR². rel_tol 1e-3: a real circulation is
                    // large against its quadrature error; noise is not (and fails to converge).
                    const double R = 0.05 * L;
                    const fields::LineIntegral loop = fields::circulation_detailed(field, r, c1 / norm(c1), R, 1e-3, 1e-14);
                    const double pi_R2 = 3.14159265358979323846 * R * R;
                    confirmed = loop.converged && std::fabs(loop.value / pi_R2 - norm(c1)) <= 0.25 * norm(c1);
                }
                if (confirmed) {
                    rep.verdict = Verdict::NonzeroCurl;
                    rep.max_relative_curl = rel;  // exceeds every earlier (non-candidate) score
                    rep.worst_curl_point = r;
                    rep.worst_curl_time = t;
                    return rep;
                }
                ++rep.unconfirmed_curl_candidates;
            } else if (rel > rep.max_relative_curl) {
                rep.max_relative_curl = rel;
                rep.worst_curl_point = r;
                rep.worst_curl_time = t;
            }
        }
        if (2 * skipped_in_slice > opt.curl_samples) too_many_curl_skips = true;
    }

    // Step 3: closed loops
    const int sizes_used = std::clamp(opt.loop_grid_levels, 0, 4);
    bool a_slice_lost_all_loops = false;
    bool path_dependent = false;
    for (const double t : times) {
        auto field = [&force, t](const Vec3& r) { return force(t, r, Vec3{}); };
        int tested_in_slice = 0;
        int skipped_in_slice = 0;
        for (int a = 0; a < 3; ++a) {  // planes with normal axis a; in-plane axes i, j, with (a, i, j) cyclic
            const int i = (a + 1) % 3;
            const int j = (a + 2) % 3;
            const double ext_i = detail::component(half, i);
            const double ext_j = detail::component(half, j);
            const double ext_a = detail::component(half, a);
            for (int plane = 0; plane < 3; ++plane) {
                const double offset = plane == 0 ? 0.0 : (plane == 1 ? -0.5 * ext_a : 0.5 * ext_a);
                for (int size = 0; size < sizes_used; ++size) {
                    const int g = detail::kLoopGridSizes[size];
                    for (int gi = 0; gi < g; ++gi) {
                        for (int gj = 0; gj < g; ++gj) {
                            const double i0 = detail::component(mid, i) - ext_i + 2.0 * ext_i * gi / g;
                            const double i1 = detail::component(mid, i) - ext_i + 2.0 * ext_i * (gi + 1) / g;
                            const double j0 = detail::component(mid, j) - ext_j + 2.0 * ext_j * gj / g;
                            const double j1 = detail::component(mid, j) - ext_j + 2.0 * ext_j * (gj + 1) / g;
                            const fields::LineIntegral I = detail::cell_circulation(field, mid, a, i, j, offset, i0, i1, j0, j1,
                                                                                    1e-2 * opt.loop_tol);
                            ++rep.loops_tested;
                            ++tested_in_slice;
                            if (!I.converged) {
                                ++rep.loops_skipped;
                                ++skipped_in_slice;
                                continue;
                            }
                            const double ratio = I.scale > 0.0 ? std::fabs(I.value) / I.scale : 0.0;
                            if (ratio > rep.max_loop_ratio) {
                                rep.max_loop_ratio = ratio;
                                Vec3 c = mid;
                                detail::component(c, a) += offset;
                                detail::component(c, i) = 0.5 * (i0 + i1);
                                detail::component(c, j) = 0.5 * (j0 + j1);
                                rep.worst_loop_center = c;
                                rep.worst_loop_time = t;
                            }
                            if (ratio > opt.loop_tol) path_dependent = true;
                        }
                    }
                }
            }
        }
        if (tested_in_slice > 0 && skipped_in_slice == tested_in_slice) a_slice_lost_all_loops = true;
    }

    // A loop with nonzero work establishes path dependence even if other loops failed.
    if (path_dependent) {
        rep.verdict = Verdict::PathDependent;
    } else if (too_many_curl_skips || a_slice_lost_all_loops) {
        rep.verdict = Verdict::Inconclusive;
        rep.note = too_many_curl_skips ? "F was not finite at more than half the curl samples of a time slice"
                                       : "every loop integral of a time slice failed to converge (a singularity on each)";
    } else {
        rep.verdict = rep.depends_on_time ? Verdict::TimeDependentPotential : Verdict::Conservative;
    }
    return rep;
}

// Splitting at rest

/// The part of F that acts on a particle at rest: (t, r, v) -> F(t, r, 0).
///
/// If this part has a potential, d(T + U)/dt = F_v·v + ∂U/∂t.
/// For drag in wind, -b(v - w), the constant term b w comes from the wind.
/// To measure all work by the fluid, pass the entire drag to energy_balance().
/// @param F force, any accepted shape (copied)
template <class Force>
[[nodiscard]] auto velocity_independent_part(Force F) {
    static_assert(detail::shape_v<Force> != detail::Shape::None, "see detail::kShapeMessage");
    return [f = detail::as_force(std::move(F))](double t, const Vec3& r, const Vec3& /*v*/) -> Vec3 {
        return f(t, r, Vec3{});
    };
}

/// F_v = F(t, r, v) - F(t, r, 0). Its power F_v·v vanishes for a
/// perpendicular force and is negative for drag in a stationary fluid.
/// Subtraction loses precision when the force at rest dominates F_v.
/// @param F force, any accepted shape (copied)
template <class Force>
[[nodiscard]] auto velocity_dependent_part(Force F) {
    static_assert(detail::shape_v<Force> != detail::Shape::None, "see detail::kShapeMessage");
    return [f = detail::as_force(std::move(F))](double t, const Vec3& r, const Vec3& v) -> Vec3 {
        return f(t, r, v) - f(t, r, Vec3{});
    };
}

}  // namespace newton::potentials
