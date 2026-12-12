#pragma once
// newton/analytic/drag.hpp — closed-form drag solutions.
//
// Linear drag admits an exact trajectory in uniform gravity. The quadratic
// solutions below cover one-dimensional motion. Dimensionless ratios and
// series expansions preserve the vacuum limit as drag approaches zero.

#include <cmath>
#include <limits>

#include <newton/core/constants.hpp>
#include <newton/core/vec3.hpp>

namespace newton::analytic {

namespace detail {

// For weak drag, 1 - exp(-u) loses precision. Use expm1 and log1p,
// then a series when a second subtraction would cause cancellation.

/// phi1(u) = (1 - e^(-u))/u; phi1(0) = 1, phi1(u) -> 1/u for large u.
/// With u = t/tau the drag-modified displacement is v0 t phi1(u).
/// @param u dimensionless time b t / m [-], >= 0
[[nodiscard]] inline double phi1(double u) {
    if (u == 0.0) return 1.0;
    return -std::expm1(-u) / u;
}

/// phi2(u) = (u - 1 + e^(-u))/u^2 = 1/2 - u/6 + u^2/24 - ...; phi2(0) = 1/2.
/// The gravity term of linear-drag motion is a t^2 phi2(u): (1/2) a t^2 in vacuum, with -u/6 as
/// the first drag correction. For u < 1 the series is summed (20 terms, truncation ~1e-21)
/// because the direct form cancels; above 1 it uses (1 - phi1(u))/u.
/// @param u dimensionless time b t / m [-], >= 0
[[nodiscard]] inline double phi2(double u) {
    if (u < 1.0) {
        double term = 0.5;  // n = 0: 1/2!
        double sum = term;
        for (int n = 1; n < 20; ++n) {
            term *= -u / static_cast<double>(n + 2);
            sum += term;
        }
        return sum;
    }
    return (1.0 - phi1(u)) / u;
}

/// psi(eps) = -(eps + ln(1 - eps))/eps^2 = 1/2 + eps/3 + eps^2/4 + ...; psi(0) = 1/2.
/// The small-drag function of linear drag: y(x) = (vy0/vx0) x - (g x^2/vx0^2) psi(eps), with the
/// 1/2 giving the vacuum parabola and eps/3 the first drag correction. For |eps| < 1/2 it uses
/// Horner evaluation of the series (56 terms) to avoid cancellation. Returns NaN for eps >= 1
/// (x past the vertical asymptote x = vx0 tau).
/// @param eps dimensionless x b/(m vx0) [-], must be < 1
[[nodiscard]] inline double psi(double eps) {
    if (!(eps < 1.0)) return std::numeric_limits<double>::quiet_NaN();
    if (std::fabs(eps) < 0.5) {
        double sum = 0.0;
        for (int n = 55; n >= 0; --n) sum = sum * eps + 1.0 / static_cast<double>(n + 2);
        return sum;
    }
    return -(eps + std::log1p(-eps)) / (eps * eps);
}

/// ln cosh(z) without overflow or cancellation. cosh z = 1 + 2 sinh^2(z/2) feeds log1p for
/// small z; for |z| > 10, ln cosh z = |z| - ln 2 + log1p(e^(-2|z|)).
/// @param z argument [-]
[[nodiscard]] inline double ln_cosh(double z) {
    const double a = std::fabs(z);
    if (a > 10.0) {
        constexpr double ln2 = 0.693147180559945309417232121458;
        return a - ln2 + std::log1p(std::exp(-2.0 * a));
    }
    const double sh = std::sinh(0.5 * a);
    return std::log1p(2.0 * sh * sh);
}

/// lambda(z) = 2 ln cosh(z)/z^2 = 1 - z^2/6 + 2 z^4/45 - ...; lambda(0) = 1.
/// The quadratic-drag fall distance is (1/2) g t^2 lambda(g t/v_ter): lambda -> 1 is vacuum free
/// fall, and for large z the distance becomes v_ter t - (v_ter^2/g) ln 2. Below |z| = 1e-3 the
/// 3-term series is used, which also avoids 0/0 at z = 0.
/// @param z dimensionless g t/v_ter [-] (0 when v_ter is infinite)
[[nodiscard]] inline double lambda(double z) {
    const double a = std::fabs(z);
    if (a < 1e-3) {
        const double z2 = z * z;
        return 1.0 - z2 / 6.0 + 2.0 * z2 * z2 / 45.0;
    }
    return 2.0 * (ln_cosh(a) / a) / a;  // two divisions: a*a could overflow
}

/// tanh(z)/z = 1 - z^2/3 + 2 z^4/15 - 17 z^6/315 + ...; value 1 at z = 0.
/// The quadratic-drag fall speed is g t tanh(z)/z with z = g t/v_ter. Below |z| = 1e-3 the
/// 3-term series is used, which makes z = 0 exact.
/// @param z dimensionless g t/v_ter [-]
[[nodiscard]] inline double tanh_over_z(double z) {
    if (std::fabs(z) < 1e-3) {
        const double z2 = z * z;
        return 1.0 - z2 / 3.0 + 2.0 * z2 * z2 / 15.0;
    }
    return std::tanh(z) / z;
}

/// ell(eps) = ln(1 + eps)/eps = 1 - eps/2 + eps^2/3 - ...; ell(0) = 1; defined for eps > -1.
/// The quadratic-drag horizontal distance is x = v0 t ell(c v0 t/m). For |eps| < 0.01 a 10-term
/// Horner series is used; log1p otherwise.
/// @param eps dimensionless c v0 t/m [-]
[[nodiscard]] inline double ln1p_over(double eps) {
    if (std::fabs(eps) < 0.01) {
        double sum = 0.0;
        for (int n = 9; n >= 0; --n) {
            const double coef = ((n % 2 == 0) ? 1.0 : -1.0) / static_cast<double>(n + 1);
            sum = sum * eps + coef;
        }
        return sum;
    }
    return std::log1p(eps) / eps;
}

}  // namespace detail

/// Parameters for the linear-drag closed forms: m a = -m g y_hat - b v (gravity along -y,
/// "y is up", plus linear drag). b = 0 is the vacuum limit, handled exactly by every function.
struct LinearDragParams {
    double m{1.0};                 ///< mass [kg]
    double b{0.0};                 ///< linear drag coefficient [kg/s], >= 0; 0 = no drag
    double g{constants::g_earth};  ///< gravitational acceleration [m/s^2]

    /// Time constant tau = m/b [s], the e-folding time of velocity relaxation. +infinity at b = 0.
    /// For display and asymptotes like x_max = vx0 tau; the closed forms use b t/m instead.
    [[nodiscard]] constexpr double tau() const { return m / b; }

    /// Terminal speed v_ter = m g / b [m/s], where drag balances gravity. +infinity at b = 0.
    [[nodiscard]] constexpr double v_ter() const { return m * g / b; }
};

/// Velocity at time t under gravity + linear drag, from initial velocity v0. With a = (0, -g, 0),
/// dv/dt = a - v/tau integrates to
///   v(t) = v0 e^(-u) + a t phi1(u),   u = b t/m = t/tau,
/// the textbook v0 e^(-t/tau) + a tau (1 - e^(-t/tau)) regrouped to avoid huge x tiny. At b = 0
/// this is exactly the vacuum v0 + a t.
/// @param p  drag/gravity parameters
/// @param v0 initial velocity [m/s]
/// @param t  elapsed time [s]
[[nodiscard]] inline Vec3 linear_drag_velocity(const LinearDragParams& p, Vec3 v0, double t) {
    const double u = p.b * t / p.m;
    const Vec3 a_grav{0.0, -p.g, 0.0};
    return v0 * std::exp(-u) + a_grav * (t * detail::phi1(u));
}

/// Position at time t under gravity + linear drag: the closed-form integral of
/// linear_drag_velocity(),
///   r(t) = r0 + v0 t phi1(u) + a t^2 phi2(u),   u = b t/m.
/// At b = 0 this is exactly the vacuum r0 + v0 t - (1/2) g t^2 y_hat. phi2 comes from its series
/// for u < 1 (see detail::phi2).
/// @param p  drag/gravity parameters
/// @param r0 initial position [m]
/// @param v0 initial velocity [m/s]
/// @param t  elapsed time [s]
[[nodiscard]] inline Vec3 linear_drag_position(const LinearDragParams& p, Vec3 r0, Vec3 v0, double t) {
    const double u = p.b * t / p.m;
    const Vec3 a_grav{0.0, -p.g, 0.0};
    return r0 + v0 * (t * detail::phi1(u)) + a_grav * (t * t * detail::phi2(u));
}

/// The exact trajectory y(x) for gravity + linear drag, launched from the origin:
///   y(x) = ((vy0+v_ter)/vx0) x + v_ter tau ln(1 - x/(vx0 tau))
///        = (vy0/vx0) x - (g x^2/vx0^2) psi(eps),   eps = b x/(m vx0).
/// Expanding ln(1 - eps) cancels the two leading terms and leaves the vacuum parabola plus
/// y ~ y_vacuum - g x^3/(3 vx0^3 tau): drag pulls the path below the parabola, growing like x^3.
/// Exact parabola at b = 0. Valid only for x < vx0 tau (eps < 1), the true vertical asymptote of
/// the path; returns NaN otherwise. detail::psi() avoids forming the cancelling terms.
/// @param p   drag/gravity parameters
/// @param vx0 initial horizontal speed [m/s], assumed > 0
/// @param vy0 initial vertical speed [m/s]
/// @param x   horizontal position [m], must satisfy x < vx0 * p.tau()
[[nodiscard]] inline double linear_drag_trajectory_y(const LinearDragParams& p, double vx0, double vy0,
                                                      double x) {
    const double eps = p.b * x / (p.m * vx0);
    return (vy0 / vx0) * x - (p.g * x * x / (vx0 * vx0)) * detail::psi(eps);
}

/// Horizontal range on level ground (y returns to 0) under gravity + linear drag, from the origin.
/// Setting y(R) = 0 in linear_drag_trajectory_y() gives the implicit equation
///   R = R_vac / (2 psi(b R/(m vx0))),   R_vac = 2 vx0 vy0/g,
/// which has no closed form; since psi >= 1/2, R <= R_vac. It is solved by bisection on
/// (0, min(R_vac, vx0 tau)): f(R) = vy0/vx0 - (g R/vx0^2) psi is positive near 0, non-positive at
/// the upper end, and strictly decreasing, so the root is unique. Bisection halves the bracket
/// until the ends are adjacent doubles.
/// Returns 0 if vy0 <= 0 or vx0 <= 0, NaN if b < 0, and exactly R_vac at b = 0.
/// @param p   drag/gravity parameters
/// @param vx0 initial horizontal speed [m/s]
/// @param vy0 initial vertical speed [m/s]
[[nodiscard]] inline double linear_drag_range(const LinearDragParams& p, double vx0, double vy0) {
    if (p.b < 0.0) return std::numeric_limits<double>::quiet_NaN();
    if (!(vy0 > 0.0) || !(vx0 > 0.0)) return 0.0;
    const double r_vac = 2.0 * vx0 * vy0 / p.g;
    if (p.b == 0.0) return r_vac;

    const double k = p.b / (p.m * vx0);  // eps = k R
    const double x_max = 1.0 / k;        // = vx0 tau, where eps = 1
    auto f = [&](double R) {
        const double eps = k * R;
        if (!(eps < 1.0)) return -std::numeric_limits<double>::infinity();
        return vy0 / vx0 - (p.g * R / (vx0 * vx0)) * detail::psi(eps);
    };
    double lo = 0.0;
    double hi = std::fmin(r_vac, x_max);
    for (int iter = 0; iter < 1200; ++iter) {  // 1200 >> needed; loop exits on adjacent doubles
        const double mid = 0.5 * (lo + hi);
        if (mid <= lo || mid >= hi) break;
        if (f(mid) > 0.0) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    return 0.5 * (lo + hi);
}

/// First-order small-drag range:
///   R ~ R_vac (1 - (4/3) eta),   R_vac = 2 vx0 vy0/g,   eta = vy0/v_ter = vy0 b/(m g),
/// from psi ~ 1/2 + eps/3 in R = R_vac/(2 psi). The next term is +(14/9) eta^2 R_vac, so this is
/// good for eta << 1 (vertical speed well below terminal speed). eta is computed as vy0 b/(m g)
/// so b = 0 gives exactly R_vac.
/// @param p   drag/gravity parameters
/// @param vx0 initial horizontal speed [m/s]
/// @param vy0 initial vertical speed [m/s]
[[nodiscard]] inline double linear_drag_range_small_drag(const LinearDragParams& p, double vx0, double vy0) {
    const double r_vac = 2.0 * vx0 * vy0 / p.g;
    const double eta = vy0 * p.b / (p.m * p.g);
    return r_vac * (1.0 - (4.0 / 3.0) * eta);
}

/// Quadratic-drag terminal speed for vertical fall, v_ter = sqrt(m g / c), where c v^2 balances
/// gravity. +infinity at c = 0.
/// @param m mass [kg]
/// @param c quadratic drag coefficient [kg/m]
/// @param g gravitational acceleration [m/s^2]
[[nodiscard]] inline double quadratic_drag_terminal_speed(double m, double c, double g) {
    return std::sqrt(m * g / c);
}

/// Fall speed under quadratic drag from rest, the exact solution of m dv/dt = m g - c v^2:
///   v(t) = v_ter tanh(g t/v_ter) = g t tanh(z)/z,   z = g t/v_ter,
/// approaching v_ter as t -> infinity. The tanh(z)/z form is free fall g t with first drag
/// correction -g t z^2/3, and stays exact (v = g t) when v_ter is infinite (c = 0).
/// @param v_ter terminal speed [m/s], from quadratic_drag_terminal_speed()
/// @param g     gravitational acceleration [m/s^2]
/// @param t     elapsed time since release [s]
[[nodiscard]] inline double quadratic_drag_fall_speed(double v_ter, double g, double t) {
    const double z = g * t / v_ter;
    return g * t * detail::tanh_over_z(z);
}

/// Fall distance under quadratic drag from rest, the time integral of quadratic_drag_fall_speed():
///   y(t) = (v_ter^2/g) ln cosh(g t/v_ter) = (1/2) g t^2 lambda(z),   z = g t/v_ter.
/// At c = 0 this is the vacuum (1/2) g t^2; for z >> 1, y ~ v_ter t - (v_ter^2/g) ln 2 (the
/// ln 2 term is the distance lost while still accelerating). detail::ln_cosh avoids the cosh
/// overflow for large z.
/// @param v_ter terminal speed [m/s], from quadratic_drag_terminal_speed()
/// @param g     gravitational acceleration [m/s^2]
/// @param t     elapsed time since release [s]
[[nodiscard]] inline double quadratic_drag_fall_distance(double v_ter, double g, double t) {
    const double z = g * t / v_ter;
    return 0.5 * g * t * (t * detail::lambda(z));
}

/// Horizontal speed under quadratic drag alone: v(t) = v0 / (1 + c v0 t / m). Power-law decay;
/// the distance grows without bound (logarithmically), unlike linear drag's finite x = vx0 tau.
/// Exact at c = 0.
/// @param m  mass [kg]
/// @param c  quadratic drag coefficient [kg/m]
/// @param v0 initial speed [m/s]
/// @param t  elapsed time [s]
[[nodiscard]] inline double quadratic_drag_horizontal_speed(double m, double c, double v0, double t) {
    return v0 / (1.0 + c * v0 * t / m);
}

/// Horizontal distance under quadratic drag alone, the integral of the speed above:
///   x(t) = (m/c) ln(1 + eps) = v0 t ln(1+eps)/eps,   eps = c v0 t/m.
/// ln(1+eps)/eps = 1 - eps/2 + ..., so x ~ v0 t (1 - eps/2); exactly v0 t at c = 0. The factored
/// form avoids infinity x 0 at c = 0 (see detail::ln1p_over).
/// @param m  mass [kg]
/// @param c  quadratic drag coefficient [kg/m]
/// @param v0 initial speed [m/s]
/// @param t  elapsed time [s]
[[nodiscard]] inline double quadratic_drag_horizontal_distance(double m, double c, double v0, double t) {
    const double eps = c * v0 * t / m;
    return v0 * t * detail::ln1p_over(eps);
}

}  // namespace newton::analytic
