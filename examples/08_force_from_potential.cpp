#include <cmath>
#include <cstdio>
#include <vector>

#include <newton/newton.hpp>

int main() {
    using namespace newton;
    constexpr double k = 8.0;  // N/m
    constexpr double x = 0.5;  // m
    const auto spring = potentials::force_from_potential(analysis::spring_U(k));
    std::printf("Spring force at x = %.2f m [N]  negative slope %.6f, -kx %.6f\n",
                x, spring(0.0, {x, 0, 0}, {}).x, -k * x);

    // A Morse well is approximately harmonic at its minimum and flattens out to the right.
    constexpr double depth = 1.0;  // J
    constexpr double width = 0.3;  // m
    const auto U = [](const Vec3& r) {
        const double stretch = 1.0 - std::exp(-r.x / width);
        return depth * stretch * stretch;
    };
    const auto force = potentials::force_from_potential(U, width);
    const Particle cart{1.0, {width, 0, 0}, {}};
    const double omega0 = std::sqrt(2.0 * depth / (cart.mass * width * width));  // sqrt(U''(0)/m)
    const double period = 2.0 * constants::pi / omega0;
    std::printf("Morse well  small-amplitude period %.6f s\n", period);

    SimOptions options;
    options.dt = 0.001;
    options.t_end = 10.0;
    for (double x0 : {0.01, width}) {
        const Particle released{cart.mass, {x0, 0, 0}, {}};
        const auto motion = simulate(released, force, options);
        const double exact = period / std::sqrt(1.0 - U(released.r) / depth);
        std::printf("Released at %.2f m  measured %.6f s, exact %.6f s\n",
                    x0, analysis::measure_period(motion), exact);
    }

    // With a moving anchor, energy changes by the integral of ∂U/∂t at fixed position.
    const auto moving_U = [](double t, const Vec3& r) {
        const Vec3 anchor{0.5 * std::cos(3.0 * t), 0, 0};
        return 0.5 * k * norm2(r - anchor);
    };
    const auto moving = simulate(cart, potentials::force_from_potential(moving_U), options);
    std::printf("Moving spring  relative energy change %.6g, balance residual %.2g\n",
                analysis::energy_drift(moving, moving_U).back(),
                analysis::energy_balance(moving, moving_U, forces::ConstantForce{}).back());

    // In a fixed well with drag, the work of the drag accounts for the lost energy.
    const forces::LinearDrag drag{0.3};
    const auto damped = simulate(cart, forces::sum(force, drag), options);
    const auto work = analysis::work_done(damped, drag);
    std::printf("Damped Morse well  work %.6f J, balance residual %.2g\n",
                work.back(), analysis::energy_balance(damped, U, drag).back());
    std::vector<std::vector<double>> rows;
    for (std::size_t i = 0; i < damped.size(); i += 10) {
        const State& s = damped.states[i];
        rows.push_back({s.t, s.r.x, analysis::total_energy(cart.mass, s, U), work[i]});
    }
    if (!io::write_csv("build/morse_damped.csv", {"t", "x", "E", "W_drag"}, rows)) {
        std::perror("build/morse_damped.csv");
        return 1;
    }
}
