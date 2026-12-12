#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

#include <newton/newton.hpp>

int main() {
    using namespace newton;
    const Particle cart{1.0, {1.0, 0.0, 0.0}, {}};
    const forces::Spring spring{1.0};
    const auto potential = analysis::spring_U(spring.k);
    const double period = 2.0 * constants::pi * std::sqrt(cart.mass / spring.k);

    SimOptions options;
    options.dt = period / 100.0;
    options.t_end = 200.0 * period;
    options.record_every = 10;

    struct Solver {
        const char* name;
        Method method;
    };
    const Solver solvers[] = {
        {"Euler", Method::Euler}, {"Semi-implicit Euler", Method::SemiImplicitEuler},
        {"Velocity Verlet", Method::VelocityVerlet}, {"RK4", Method::RK4}
    };

    // Exact E is constant. The final error alone can hide large oscillations during the run.
    std::printf("Relative energy error over 200 periods at dt = T/100, E(0) = %.2f J\n", potential(cart.r));
    std::printf("%-20s %16s %18s\n", "Method", "Final", "Max |error|");
    std::vector<std::vector<double>> rows;
    for (const auto& solver : solvers) {
        options.method = solver.method;
        const Trajectory motion = simulate(cart, spring, options);
        const auto drift = analysis::energy_drift(motion, potential);
        if (rows.empty()) {
            for (const auto& s : motion.states) rows.push_back({s.t});
        }
        double peak = 0.0;
        for (std::size_t i = 0; i < drift.size(); ++i) {
            rows[i].push_back(drift[i]);
            peak = std::max(peak, std::abs(drift[i]));
        }
        std::printf("%-20s %16.6g %18.6g\n", solver.name, drift.back(), peak);
    }
    if (!io::write_csv("build/energy_drift.csv", {"t", "E_euler", "E_semi", "E_verlet", "E_rk4"}, rows)) {
        std::perror("build/energy_drift.csv");
        return 1;
    }
}
