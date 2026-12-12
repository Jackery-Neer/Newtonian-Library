// RK4 integrates constant acceleration exactly up to rounding. Bisection locates
// impact and the apex between steps.

#include <cmath>
#include <cstdio>

#include <newton/newton.hpp>

using namespace newton;

namespace {
void row(const char* label, double value) { std::printf("%-28s % .6g\n", label, value); }
}  // namespace

int main() {
    std::printf("=== free fall from rest ===\n");
    const double h0 = 100.0;              // drop height [m]
    const double g = constants::g_earth;  // [m/s^2]

    // Mass is irrelevant to the trajectory: the force is m*g, so a = g.
    const Particle drop{/*mass=*/2.0, /*r=*/Vec3{0.0, h0, 0.0}, /*v=*/Vec3{}};
    const forces::UniformGravity gravity{drop.mass};

    SimOptions drop_opt;
    drop_opt.t0 = 0.0;
    drop_opt.t_end = 10.0;  // upper bound if no impact occurs
    drop_opt.dt = 1e-3;
    drop_opt.method = Method::RK4;

    const Trajectory drop_traj = simulate_until(drop, gravity, drop_opt, events::ground_impact(0.0));
    const State& impact = drop_traj.back();

    const double t_impact_analytic = std::sqrt(2.0 * h0 / g);  // 0 = h0 - 1/2 g t^2
    const double v_impact_analytic = -g * t_impact_analytic;   // v = -g t, downward

    row("numeric impact time [s]", impact.t);
    row("analytic impact time [s]", t_impact_analytic);
    row("numeric impact v.y [m/s]", impact.v.y);
    row("analytic impact v.y [m/s]", v_impact_analytic);
    std::printf("\n");

    std::printf("=== vacuum projectile launched at 45 deg ===\n");
    const double v0 = 20.0;                        // launch speed [m/s]
    const double theta = 45.0 * constants::deg;    // launch angle [rad]

    const Particle shot{/*mass=*/1.0, /*r=*/Vec3{},
                         /*v=*/Vec3{v0 * std::cos(theta), v0 * std::sin(theta), 0.0}};
    const forces::UniformGravity shot_gravity{shot.mass};

    SimOptions shot_opt;
    shot_opt.t0 = 0.0;
    shot_opt.t_end = 10.0;
    shot_opt.dt = 1e-4;
    shot_opt.method = Method::RK4;

    // Stop when the projectile returns to its launch height.
    const Trajectory range_traj = simulate_until(shot, shot_gravity, shot_opt, events::ground_impact(0.0));
    const State& landing = range_traj.back();

    // A second run stopped at the apex (v.y == 0) gives the peak height.
    const Trajectory apex_traj = simulate_until(shot, shot_gravity, shot_opt, events::apex());
    const State& apex_state = apex_traj.back();

    const double range_analytic = analytic::range(v0, theta, g);
    const double apex_analytic = analytic::apex_height(v0, theta, g);
    const double tof_analytic = analytic::time_of_flight(v0, theta, g);

    row("numeric range [m]", landing.r.x);
    row("analytic range [m]", range_analytic);
    row("numeric apex height [m]", apex_state.r.y);
    row("analytic apex height [m]", apex_analytic);
    row("numeric time of flight [s]", landing.t);
    row("analytic time of flight [s]", tof_analytic);

    // Energy conservation predicts equal speeds at equal heights.
    row("launch speed [m/s]", v0);
    row("impact speed [m/s]", norm(landing.v));

    return 0;
}
