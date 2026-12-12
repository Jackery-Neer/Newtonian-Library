#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

#include <newton/newton.hpp>

int main() {
    using namespace newton;
    const Particle cart{1.0, {0.10, 0.0, 0.0}, {}};  // released from rest
    const forces::Spring spring{4.0};
    const double omega0 = std::sqrt(spring.k / cart.mass);
    const analytic::SHM exact{omega0, cart.r.x, cart.v.x};

    SimOptions options;
    options.t_end = 8.0;
    options.dt = 0.001;
    const auto motion = simulate(cart, spring, options);
    std::printf("Free oscillation of a %.1f kg cart on a %.1f N/m spring\n", cart.mass, spring.k);
    std::printf("Period [s]     measured %.6f, 2 pi sqrt(m/k) %.6f\n",
                analysis::measure_period(motion), exact.period());
    std::printf("Amplitude [m]  measured %.6f, analytical %.6f\n",
                analysis::measure_amplitude(motion, 0.0), exact.amplitude());

    // Each column starts at the same displacement. Critical damping occurs at beta = omega0.
    std::vector<std::vector<double>> damping;
    for (const State& s : motion.states) damping.push_back({s.t});
    for (double beta : {0.3 * omega0, omega0, 3.0 * omega0}) {
        const forces::LinearDrag drag{2.0 * cart.mass * beta};
        const auto damped = simulate(cart, forces::sum(spring, drag), options);
        const analytic::DampedOscillator solution{omega0, beta, cart.r.x, cart.v.x};
        double max_error = 0.0;
        for (std::size_t i = 0; i < damped.size(); ++i) {
            const State& s = damped.states[i];
            damping[i].push_back(s.r.x);
            max_error = std::max(max_error, std::abs(s.r.x - solution.x(s.t)));
        }
        std::printf("beta/omega0 = %.1f, maximum position error %.2g m\n", beta / omega0, max_error);
    }
    if (!io::write_csv("build/damping_regimes.csv", {"t", "x_underdamped", "x_critical", "x_overdamped"}, damping)) {
        std::perror("build/damping_regimes.csv");
        return 1;
    }

    // Wait ten damping times before measuring the driven response.
    const double beta = 0.1 * omega0;
    const forces::LinearDrag drag{2.0 * cart.mass * beta};
    const Particle at_rest{cart.mass, {}, {}};
    const double start = 10.0 / beta;
    options.dt = 0.01;
    options.t_end = start + 20.0;
    std::vector<std::vector<double>> resonance;
    for (int i = 20; i <= 200; ++i) {
        const double omega = i * omega0 / 100.0;
        const forces::SinusoidalDrive drive{1.0, omega};
        const auto driven = simulate(at_rest, forces::sum(spring, drag, drive), options);
        const analytic::DrivenOscillator response{omega0, beta, drive.F0 / cart.mass, omega};
        resonance.push_back({omega, analysis::measure_amplitude(driven, start), response.amplitude()});
    }
    const auto peak = std::max_element(resonance.begin(), resonance.end(),
                                       [](const auto& a, const auto& b) { return a[1] < b[1]; });
    std::printf("Resonance [rad/s]  measured %.3f, analytical %.3f\n",
                (*peak)[0], analytic::DrivenOscillator{omega0, beta}.resonant_omega());
    if (!io::write_csv("build/resonance.csv", {"omega", "amplitude_numeric", "amplitude_analytic"}, resonance)) {
        std::perror("build/resonance.csv");
        return 1;
    }
}
