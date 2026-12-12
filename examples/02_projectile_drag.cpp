// Compare a baseball's flight in vacuum, with linear drag F = -b v,
// and with quadratic drag F = -c |v| v.

#include <cmath>
#include <cstdio>
#include <vector>

#include <newton/newton.hpp>

using namespace newton;

namespace {
void row(const char* label, double value) { std::printf("%-28s % .6g\n", label, value); }

// Launch and land at y = 0.
template <class Force>
Trajectory launch(double mass, double v0, double theta, Force&& force, double dt) {
    const Particle p{mass, Vec3{}, Vec3{v0 * std::cos(theta), v0 * std::sin(theta), 0.0}};
    SimOptions opt;
    opt.t0 = 0.0;
    opt.t_end = 20.0;  // upper bound if no impact occurs
    opt.dt = dt;
    opt.method = Method::RK4;
    return simulate_until(p, force, opt, events::ground_impact(0.0));
}
}  // namespace

int main() {
    const double D = 0.07;                        // baseball diameter [m]
    const double mass = 0.145;                    // baseball mass [kg]
    const double v0 = 30.0;                        // launch speed [m/s]
    const double theta = 45.0 * constants::deg;    // launch angle [rad]
    const double g = constants::g_earth;

    const double b = forces::linear_drag_sphere_air(D);     // [kg/s]
    const double c = forces::quadratic_drag_sphere_air(D);  // [kg/m]

    const forces::UniformGravity gravity{mass};
    const auto& vacuum_force = gravity;
    const auto linear_force = forces::sum(gravity, forces::LinearDrag{b});
    const auto quadratic_force = forces::sum(gravity, forces::QuadraticDrag{c});

    const Trajectory vac_traj = launch(mass, v0, theta, vacuum_force, 1e-4);
    const Trajectory lin_traj = launch(mass, v0, theta, linear_force, 1e-4);
    const Trajectory quad_traj = launch(mass, v0, theta, quadratic_force, 1e-4);

    std::printf("Baseball (%.3f kg, %.2f m diameter) launched at %.1f m/s\n", mass, D, v0);
    std::printf("=== range at %.0f deg with and without drag ===\n", theta / constants::deg);
    row("vacuum range [m]", vac_traj.back().r.x);
    row("analytic vacuum range [m]", analytic::range(v0, theta, g));
    row("linear-drag range [m]", lin_traj.back().r.x);
    row("quadratic-drag range [m]", quad_traj.back().r.x);
    row("quadratic/vacuum ratio", quad_traj.back().r.x / vac_traj.back().r.x);
    std::printf("\n");

    // Solve the analytic trajectory y(R) = 0 by bisection. For eta = vy0/v_ter << 1,
    // the first-order estimate is R ~ R_vac (1 - 4 eta/3).
    const analytic::LinearDragParams lin_params{mass, b, g};
    const double vx0 = v0 * std::cos(theta);
    const double vy0 = v0 * std::sin(theta);
    const double eta = vy0 * b / (mass * g);
    const double R_lin = analytic::linear_drag_range(lin_params, vx0, vy0);
    const double R_small = analytic::linear_drag_range_small_drag(lin_params, vx0, vy0);
    std::printf("=== linear drag: analytic range vs simulation ===\n");
    row("simulated linear range [m]", lin_traj.back().r.x);
    row("analytic linear range [m]", R_lin);
    row("eta = vy0/v_ter", eta);
    row("small-drag range [m]", R_small);
    row("small-drag error [m]", R_small - R_lin);
    std::printf("\n");

    // The series IDs 0, 1 and 2 identify vacuum, linear drag and quadratic drag.
    std::vector<std::vector<double>> rows;
    auto append_series = [&rows](double series_id, const Trajectory& traj) {
        for (const State& s : traj.states) rows.push_back({series_id, s.t, s.r.x, s.r.y});
    };
    append_series(0.0, vac_traj);
    append_series(1.0, lin_traj);
    append_series(2.0, quad_traj);
    const bool wrote_csv = io::write_csv("build/projectile_drag.csv", {"series", "t", "x", "y"}, rows);
    std::printf("%-28s %s\n", "wrote projectile_drag.csv", wrote_csv ? "ok" : "FAILED");
    std::printf("\n");

    // Sweep launch angles in 0.25 degree steps at constant launch speed.
    std::printf("=== optimal launch angle, quadratic drag ===\n");
    double best_theta_deg = 0.0;
    double best_range = -1.0;
    for (double theta_deg = 20.0; theta_deg <= 60.0; theta_deg += 0.25) {
        const double th = theta_deg * constants::deg;
        const Trajectory t = launch(mass, v0, th, forces::sum(gravity, forces::QuadraticDrag{c}), 1e-3);
        const double r = t.back().r.x;
        if (r > best_range) {
            best_range = r;
            best_theta_deg = theta_deg;
        }
    }
    row("optimal angle [deg]", best_theta_deg);
    row("optimal range [m]", best_range);
    row("range at 45 deg [m]", quad_traj.back().r.x);
    return wrote_csv ? 0 : 1;
}
