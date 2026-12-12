#pragma once
// newton/analytic/oscillator.hpp — closed-form oscillator solutions for a scalar coordinate x(t):
//   SHM              ẍ + ω0² x = 0
//   DampedOscillator ẍ + 2β ẋ + ω0² x = 0
//   DrivenOscillator ẍ + 2β ẋ + ω0² x = f0 cos(ω t)   (steady state)

#include <cmath>

#include <newton/core/constants.hpp>

namespace newton::analytic {

/// Simple harmonic motion x(t) = A cos(ω0 t - δ), fitted to x(0) = x0, v(0) = v0.
struct SHM {
    double omega0{1.0};  ///< natural frequency, sqrt(k/m) [rad/s]
    double x0{0.0};      ///< initial position [m]
    double v0{0.0};      ///< initial velocity [m/s]

    /// Amplitude A = sqrt(x0² + (v0/ω0)²) [m].
    [[nodiscard]] double amplitude() const {
        const double c2 = v0 / omega0;
        return std::sqrt(x0 * x0 + c2 * c2);
    }

    /// Phase δ (rad) such that x0 = A cos(δ), v0/ω0 = A sin(δ).
    [[nodiscard]] double phase() const { return std::atan2(v0 / omega0, x0); }

    /// Position at time t. Written as x0 cos(ω0 t) + (v0/ω0) sin(ω0 t), equal to
    /// amplitude()*cos(ω0 t - phase()) but with x(0) == x0 exactly.
    [[nodiscard]] double x(double t) const {
        return x0 * std::cos(omega0 * t) + (v0 / omega0) * std::sin(omega0 * t);
    }

    /// Velocity at time t (derivative of x(t)).
    [[nodiscard]] double v(double t) const {
        return -x0 * omega0 * std::sin(omega0 * t) + v0 * std::cos(omega0 * t);
    }

    /// Period T = 2π/ω0 [s], independent of amplitude.
    [[nodiscard]] constexpr double period() const { return 2.0 * constants::pi / omega0; }

    /// Total mechanical energy E = ½ m v0² + ½ m ω0² x0² = ½ m ω0² A², constant in time.
    /// @param m mass [kg]
    [[nodiscard]] constexpr double energy(double m) const {
        return 0.5 * m * (omega0 * omega0 * x0 * x0 + v0 * v0);
    }
};

/// The damping regime of an oscillator, classified by β vs ω0.
enum class Regime { Undamped, Underdamped, CriticallyDamped, Overdamped };

/// Damped oscillator ẍ + 2β ẋ + ω0² x = 0, fitted to x(0) = x0, v(0) = v0. x(t) and v(t)
/// dispatch on regime(), so all four regimes are covered.
struct DampedOscillator {
    double omega0;   ///< undamped natural frequency, sqrt(k/m) [rad/s]
    double beta;     ///< damping rate, b/(2m) [rad/s]
    double x0{1.0};  ///< initial position [m]
    double v0{0.0};  ///< initial velocity [m/s]

    /// Classifies the regime from β vs ω0. β = 0 is Undamped. The underdamped and overdamped
    /// formulas divide by ω1 and s, which vanish at β = ω0, so |β - ω0| <= 1e-9 ω0 is treated
    /// as CriticallyDamped, whose (C1 + C2 t) e^(-βt) form stays finite there.
    [[nodiscard]] Regime regime() const {
        constexpr double kRelEps = 1e-9;  // relative to omega0
        if (beta == 0.0) return Regime::Undamped;
        if (std::abs(beta - omega0) <= kRelEps * omega0) return Regime::CriticallyDamped;
        return beta < omega0 ? Regime::Underdamped : Regime::Overdamped;
    }

    /// Damped angular frequency ω1 = sqrt(ω0² - β²) [rad/s]. Only meaningful for
    /// Undamped/Underdamped; returns NaN for β > ω0 (overdamped motion doesn't oscillate).
    [[nodiscard]] double omega1() const { return std::sqrt(omega0 * omega0 - beta * beta); }

    /// Position at time t, in all four regimes.
    [[nodiscard]] double x(double t) const {
        switch (regime()) {
            case Regime::Overdamped: {
                const double s = std::sqrt(beta * beta - omega0 * omega0);
                const double r_plus = -beta + s;
                const double r_minus = -beta - s;
                const double c_plus = (v0 - r_minus * x0) / (r_plus - r_minus);
                const double c_minus = -(v0 - r_plus * x0) / (r_plus - r_minus);
                return c_plus * std::exp(r_plus * t) + c_minus * std::exp(r_minus * t);
            }
            case Regime::CriticallyDamped: {
                // x = (C1 + C2 t) e^(-βt), C1 = x0, C2 = v0 + β x0.
                const double c1 = x0;
                const double c2 = v0 + beta * x0;
                return (c1 + c2 * t) * std::exp(-beta * t);
            }
            case Regime::Undamped:
            case Regime::Underdamped:
            default: {
                // x = e^(-βt)[x0 cos(ω1 t) + ((v0+βx0)/ω1) sin(ω1 t)]; at β = 0, ω1 = ω0 (plain SHM).
                const double w1 = omega1();
                const double b_coeff = (v0 + beta * x0) / w1;
                return std::exp(-beta * t) * (x0 * std::cos(w1 * t) + b_coeff * std::sin(w1 * t));
            }
        }
    }

    /// Velocity at time t (derivative of x(t)), in all four regimes.
    [[nodiscard]] double v(double t) const {
        switch (regime()) {
            case Regime::Overdamped: {
                const double s = std::sqrt(beta * beta - omega0 * omega0);
                const double r_plus = -beta + s;
                const double r_minus = -beta - s;
                const double c_plus = (v0 - r_minus * x0) / (r_plus - r_minus);
                const double c_minus = -(v0 - r_plus * x0) / (r_plus - r_minus);
                return c_plus * r_plus * std::exp(r_plus * t) + c_minus * r_minus * std::exp(r_minus * t);
            }
            case Regime::CriticallyDamped: {
                const double c1 = x0;
                const double c2 = v0 + beta * x0;
                return (c2 - beta * (c1 + c2 * t)) * std::exp(-beta * t);
            }
            case Regime::Undamped:
            case Regime::Underdamped:
            default: {
                // Differentiating x(t) with ω1² = ω0² - β² makes the cos coefficient exactly v0.
                const double w1 = omega1();
                const double sin_coeff = (beta * v0 + omega0 * omega0 * x0) / w1;
                return std::exp(-beta * t) * (v0 * std::cos(w1 * t) - sin_coeff * std::sin(w1 * t));
            }
        }
    }

    /// Logarithmic decrement ln(x_n / x_{n+1}) = 2πβ/ω1, the log ratio of successive peaks.
    /// Use for underdamped motion. At critical damping ω1 vanishes.
    [[nodiscard]] double log_decrement() const { return 2.0 * constants::pi * beta / omega1(); }
};

/// Steady-state response of a damped, driven oscillator ẍ + 2β ẋ + ω0² x = f0 cos(ω t):
/// x_p(t) = amplitude() * cos(ω t - phase()). The transient (decaying like e^(-βt)) is not
/// included; see DampedOscillator.
struct DrivenOscillator {
    double omega0{1.0};  ///< undamped natural frequency, sqrt(k/m) [rad/s]
    double beta{0.0};    ///< damping rate, b/(2m) [rad/s]
    double f0{0.0};      ///< driving acceleration amplitude, F0/m [m/s^2]
    double omega{1.0};   ///< driving angular frequency [rad/s]

    /// Steady-state amplitude A(ω) = f0 / sqrt((ω0²-ω²)² + 4β²ω²).
    [[nodiscard]] double amplitude() const {
        const double detune = omega0 * omega0 - omega * omega;
        return f0 / std::sqrt(detune * detune + 4.0 * beta * beta * omega * omega);
    }

    /// Steady-state phase lag δ in (0, π), tan δ = 2βω/(ω0²-ω²): δ -> 0 far below resonance,
    /// π/2 at ω = ω0, π far above. atan2 keeps it in [0, π] because 2βω >= 0.
    [[nodiscard]] double phase() const {
        return std::atan2(2.0 * beta * omega, omega0 * omega0 - omega * omega);
    }

    /// Driving frequency at which amplitude() peaks: ω_res = sqrt(ω0²-2β²). An interior peak
    /// requires β < ω0/√2. Equality gives zero and stronger damping gives NaN.
    [[nodiscard]] double resonant_omega() const { return std::sqrt(omega0 * omega0 - 2.0 * beta * beta); }

    /// Quality factor Q = ω0/(2β), the sharpness of the resonance. +infinity at β = 0.
    [[nodiscard]] double quality_factor() const { return omega0 / (2.0 * beta); }

    /// Full width at half maximum of A²(ω), 2β, for weak damping (β ≪ ω0) where A²(ω) is
    /// approximately Lorentzian.
    [[nodiscard]] constexpr double fwhm() const { return 2.0 * beta; }
};

}  // namespace newton::analytic
