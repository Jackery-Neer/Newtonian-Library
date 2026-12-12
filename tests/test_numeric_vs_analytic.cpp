// tests/test_numeric_vs_analytic.cpp — the numerical machinery (forces + integrators + simulate())
// reproduces every closed-form solution in newton::analytic on real physical setups.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

#include "test_util.hpp"
#include <newton/newton.hpp>

using namespace newton;

int main() {
    // Linear drag: the exact 2D trajectory y(x).
    {
        const double m = 1.0, b = 0.5, g = constants::g_earth;
        analytic::LinearDragParams params{m, b, g};
        const double vx0 = 10.0, vy0 = 5.0;
        // x -> vx0*tau = 20 m as t -> infinity; running to t=1.5s keeps x well
        // inside that asymptote (x(1.5) ~ 10.6 m) so y(x) stays finite.

        Particle p{m, Vec3{}, Vec3{vx0, vy0, 0.0}};
        auto force = forces::sum(forces::UniformGravity{m}, forces::LinearDrag{b});
        SimOptions opt;
        opt.t0 = 0.0;
        opt.t_end = 1.5;
        opt.dt = 1e-4;
        opt.method = Method::RK4;
        const Trajectory traj = simulate(p, force, opt);

        double max_err = 0.0;
        for (const State& s : traj.states) {
            if (s.r.x <= 0.0) continue;  // y(x) is undefined/trivial at x=0 (log(1)=0, skip the singular start)
            const double y_exact = analytic::linear_drag_trajectory_y(params, vx0, vy0, s.r.x);
            max_err = std::fmax(max_err, std::fabs(s.r.y - y_exact));
        }
        NT_CHECK(max_err < 1e-6);  // rtol 1e-6 with RK4 dt=1e-4 (actual error ~1e-13)
    }

    // Quadratic drag: vertical fall from rest, the one nonlinear-drag case with a closed form:
    // tanh speed profile and its terminal-velocity limit.
    {
        const double m = 1.0, c = 0.1, g = constants::g_earth;
        const double v_ter = analytic::quadratic_drag_terminal_speed(m, c, g);

        Particle p{m, Vec3{}, Vec3{}};  // dropped from rest
        auto force = forces::sum(forces::UniformGravity{m}, forces::QuadraticDrag{c});
        SimOptions opt;
        opt.t0 = 0.0;
        opt.t_end = 3.0;  // ~3 characteristic times v_ter/g; enough to approach v_ter, not enough to saturate to roundoff
        opt.dt = 1e-3;
        opt.method = Method::RK4;
        const Trajectory traj = simulate(p, force, opt);

        double max_err_v = 0.0, max_err_y = 0.0;
        for (const State& s : traj.states) {
            const double speed_exact = analytic::quadratic_drag_fall_speed(v_ter, g, s.t);
            const double dist_exact = analytic::quadratic_drag_fall_distance(v_ter, g, s.t);
            max_err_v = std::fmax(max_err_v, std::fabs(-s.v.y - speed_exact));  // falling: v.y < 0
            max_err_y = std::fmax(max_err_y, std::fabs(-s.r.y - dist_exact));   // falling: r.y < 0
        }
        NT_CHECK(max_err_v < 1e-6);
        NT_CHECK(max_err_y < 1e-6);

        // Terminal-velocity approach: after ~3 characteristic times, speed is
        // within 1% of v_ter (tanh(3) = 0.995, so this is the physics, not
        // just integrator slop).
        const double final_speed = -traj.back().v.y;
        NT_CHECK(std::fabs(final_speed - v_ter) / v_ter < 0.01);
    }

    // Underdamped oscillator vs closed form: a velocity-dependent force (LinearDrag) through RK4.
    {
        const double m = 1.0, k = 4.0, b = 0.4;
        const double omega0 = std::sqrt(k / m);
        const double beta = b / (2.0 * m);
        const double omega1 = std::sqrt(omega0 * omega0 - beta * beta);
        const double T1 = 2.0 * constants::pi / omega1;

        Particle p{m, Vec3{1.0, 0.0, 0.0}, Vec3{}};
        auto force = forces::sum(forces::Spring{k, Vec3{}, 0.0}, forces::LinearDrag{b});
        SimOptions opt;
        opt.t0 = 0.0;
        opt.t_end = 3.0 * T1;
        opt.dt = T1 / 1000.0;
        opt.method = Method::RK4;
        const Trajectory traj = simulate(p, force, opt);

        analytic::DampedOscillator ref{omega0, beta, 1.0, 0.0};
        double max_err = 0.0;
        for (const State& s : traj.states) {
            max_err = std::fmax(max_err, std::fabs(s.r.x - ref.x(s.t)));
        }
        NT_CHECK(max_err < 1e-6);
    }

    // Driven damped oscillator: steady-state amplitude within 0.5%. A time-dependent drive
    // catches an RK4 stage-time bug (t_n used where t_n + dt/2 belongs) that an autonomous force can't.
    {
        const double m = 1.0, k = 4.0, b = 0.4, F0 = 1.0, omega = 1.0;
        const double omega0 = std::sqrt(k / m);
        const double beta = b / (2.0 * m);
        const double f0 = F0 / m;

        Particle p{m, Vec3{}, Vec3{}};
        auto force = forces::sum(forces::Spring{k, Vec3{}, 0.0}, forces::LinearDrag{b},
                                  forces::SinusoidalDrive{F0, omega, 0.0, Vec3{1.0, 0.0, 0.0}});
        const double T_drive = 2.0 * constants::pi / omega;
        SimOptions opt;
        opt.t0 = 0.0;
        opt.t_end = 60.0;  // >> 1/beta = 5 s: the transient has long decayed
        opt.dt = T_drive / 200.0;
        opt.method = Method::RK4;
        const Trajectory traj = simulate(p, force, opt);

        analytic::DrivenOscillator ref{omega0, beta, f0, omega};
        const double amp_measured = analysis::measure_amplitude(traj, 40.0);  // 8 damping times in
        const double amp_exact = ref.amplitude();
        NT_CHECK(std::fabs(amp_measured - amp_exact) / amp_exact < 0.005);  // within 0.5%
    }

    // Rocket motion during the burn, including the final instant of thrust.
    {
        const systems::RocketParams rp{1000.0, 200.0, 2500.0, 50.0, constants::g_earth};
        const double duration = systems::burn_time(rp);
        NT_CHECK(duration == 16.0);

        const auto check_accuracy = [&](const std::vector<systems::RocketSample>& samples) {
            bool accurate = true;
            for (const auto& s : samples) {
                const double v = analytic::rocket_velocity_gravity(rp.v_ex, rp.m0, rp.burn_rate, rp.g, s.t);
                // Integrating v(t) from rest gives the altitude.
                const double m = rp.m0 - rp.burn_rate * s.t;
                const double y = rp.v_ex * (s.t - m / rp.burn_rate * std::log(rp.m0 / m))
                                 - 0.5 * rp.g * s.t * s.t;
                accurate = accurate && std::fabs(s.v - v) < 1e-6 && std::fabs(s.y - y) < 1e-6;
            }
            NT_CHECK(accurate);
        };
        const auto same_flight = [](const auto& a, const auto& b) {
            return std::equal(a.begin(), a.end(), b.begin(), b.end(), [](const auto& x, const auto& y) {
                return x.t == y.t && x.m == y.m && x.v == y.v && x.y == y.y;
            });
        };

        const auto by_default = systems::simulate_rocket(rp);
        NT_CHECK(by_default.size() == 1001);
        NT_CHECK(same_flight(by_default, systems::simulate_rocket(rp, duration / 1000.0)));
        check_accuracy(by_default);

        const auto burn = systems::simulate_rocket(rp, 0.01);
        NT_CHECK(burn.size() == 1601);
        NT_CHECK(burn.back().t == duration);
        NT_CHECK(burn.back().m == rp.m_dry);
        NT_CHECK(same_flight(burn, systems::simulate_rocket(rp, 0.01, duration)));
        check_accuracy(burn);

        const auto partial = systems::simulate_rocket(rp, 0.01, 8.0);
        NT_CHECK(partial.back().t == 8.0);
        NT_CHECK(partial.back().m == rp.m0 - rp.burn_rate * 8.0);
        check_accuracy(partial);
    }

    // Rocket input contract and exact endpoints: invalid values must fail before a division by zero.
    {
        const systems::RocketParams good{10.0, 2.0, 100.0, 2.0, constants::g_earth};  // burn_time 4.0

        // dt that does not divide the burn: both endpoints still exact.
        const auto flight = systems::simulate_rocket(good, 0.7);
        NT_CHECK(flight.front().t == 0.0);
        NT_CHECK(flight.back().t == 4.0);
        NT_CHECK(flight.back().m == good.m_dry);
        bool increasing = true;
        for (std::size_t i = 1; i < flight.size(); ++i) increasing = increasing && flight[i].t > flight[i - 1].t;
        NT_CHECK(increasing);

        // dt larger than the burn: one step, two samples.
        const auto one_step = systems::simulate_rocket(good, 100.0);
        NT_CHECK(one_step.size() == 2);
        NT_CHECK(one_step.back().t == 4.0);

        // Coast for a fraction of a step or long enough to pass the apex.
        for (double t_end : {4.3, 20.3}) {
            const auto coast = systems::simulate_rocket(good, 0.7, t_end);
            NT_CHECK(coast.front().t == 0.0);
            NT_CHECK(coast.back().t == t_end);
            if (t_end == 20.3) NT_CHECK(coast.back().v < 0.0);
            std::size_t burnout_samples = 0;
            std::size_t burnout_index = 0;
            for (std::size_t i = 0; i < coast.size(); ++i) {
                if (coast[i].t == 4.0) {
                    ++burnout_samples;
                    burnout_index = i;
                }
            }
            NT_CHECK(burnout_samples == 1);
            const auto& b = coast[burnout_index];
            NT_CHECK(b.m == good.m_dry);
            NT_CHECK(b.v == flight.back().v && b.y == flight.back().y);
            bool free_fall = true;
            for (const auto& s : coast) {
                if (!(s.t > 4.0)) continue;
                const double dtc = s.t - 4.0;
                const double v_exact = b.v - good.g * dtc;
                const double y_exact = b.y + b.v * dtc - 0.5 * good.g * dtc * dtc;
                free_fall = free_fall && s.m == good.m_dry &&
                            std::fabs(s.v - v_exact) < 1e-9 * std::fmax(1.0, std::fabs(b.v)) &&
                            std::fabs(s.y - y_exact) < 1e-9 * std::fmax(1.0, std::fabs(b.y));
            }
            NT_CHECK(free_fall);
        }

        // Zero duration: just the initial sample.
        {
            const auto none = systems::simulate_rocket(good, 0.1, 0.0);
            NT_CHECK(none.size() == 1);
            NT_CHECK(none[0].t == 0.0 && none[0].m == good.m0 && none[0].v == 0.0 && none[0].y == 0.0);
        }

        const auto rejects = [](auto&& call) {
            try {
                call();
            } catch (const std::invalid_argument&) {
                return true;
            } catch (...) {
                return false;
            }
            return false;
        };
        const double nan = std::numeric_limits<double>::quiet_NaN();
        const double inf = std::numeric_limits<double>::infinity();
        const auto bad_rockets = {
            systems::RocketParams{0.0, 2.0, 100.0, 2.0, 9.8},   systems::RocketParams{10.0, 0.0, 100.0, 2.0, 9.8},
            systems::RocketParams{10.0, 10.0, 100.0, 2.0, 9.8}, systems::RocketParams{10.0, 20.0, 100.0, 2.0, 9.8},
            systems::RocketParams{10.0, 2.0, 100.0, 0.0, 9.8},  systems::RocketParams{10.0, 2.0, 100.0, nan, 9.8},
            systems::RocketParams{10.0, 2.0, -1.0, 2.0, 9.8},  systems::RocketParams{10.0, 2.0, 100.0, 2.0, inf},
        };
        for (const auto& bad : bad_rockets) {
            NT_CHECK(rejects([&] { (void)systems::simulate_rocket(bad); }));
            NT_CHECK(rejects([&] { (void)systems::simulate_rocket(bad, 0.1); }));
            NT_CHECK(rejects([&] { (void)systems::simulate_rocket(bad, 0.1, 1.0); }));
        }
        NT_CHECK(rejects([&] { (void)systems::simulate_rocket(good, 0.0); }));
        NT_CHECK(rejects([&] { (void)systems::simulate_rocket(good, -0.1); }));
        NT_CHECK(rejects([&] { (void)systems::simulate_rocket(good, nan); }));
        NT_CHECK(rejects([&] { (void)systems::simulate_rocket(good, inf); }));
        NT_CHECK(rejects([&] { (void)systems::simulate_rocket(good, std::numeric_limits<double>::denorm_min()); }));

        // Reject invalid end times and steps, even on a partial burn.
        NT_CHECK(rejects([&] { (void)systems::simulate_rocket(good, 0.1, -1.0); }));
        NT_CHECK(rejects([&] { (void)systems::simulate_rocket(good, 0.1, nan); }));
        NT_CHECK(rejects([&] { (void)systems::simulate_rocket(good, 0.1, inf); }));
        NT_CHECK(rejects([&] { (void)systems::simulate_rocket(good, 0.0, 1.0); }));
    }

    // simulate_until: the event-refined projectile range matches the vacuum analytic range to 1e-9
    // relative, rather than an O(dt) crossing.
    {
        const double v0 = 20.0, theta = constants::pi / 6.0, g = constants::g_earth;
        Particle p{1.0, Vec3{}, Vec3{v0 * std::cos(theta), v0 * std::sin(theta), 0.0}};
        forces::UniformGravity force{1.0};  // vacuum: no drag
        SimOptions opt;
        opt.t0 = 0.0;
        opt.t_end = 10.0;
        opt.dt = 0.01;  // deliberately coarse: refinement, not fine dt, should carry the accuracy
        opt.method = Method::RK4;
        const Trajectory traj = simulate_until(p, force, opt, events::ground_impact());

        const double range_exact = analytic::range(v0, theta, g);
        const double T_exact = analytic::time_of_flight(v0, theta, g);
        NT_CLOSE(traj.back().r.x, range_exact, 1e-9);
        NT_CLOSE(traj.back().t, T_exact, 1e-9);
        // At dt=0.01 the naive first-sign-change answer is off by O(dt * vx) ~ 0.17 m, so 1e-9 really
        // checks that refinement happened.
        NT_CHECK(std::fabs(traj.back().r.x - range_exact) < 1e-6);
    }

    // Linear drag, small-b regime and range: RK4 against the closed forms. At b = 1e-10 the old
    // tau*(1 - e^(-t/tau)) form returned 24 km for a 19.5 m flight; RK4 never divides by b.
    {
        const double g = constants::g_earth;
        const double m = 1.0;
        const double theta = 45.0 * constants::deg;
        const double vx0 = 30.0 * std::cos(theta), vy0 = 30.0 * std::sin(theta);
        for (double b : {0.0, 1e-10, 1e-6, 0.05}) {
            const analytic::LinearDragParams params{m, b, g};
            Particle p{m, Vec3{}, Vec3{vx0, vy0, 0.0}};
            auto force = forces::sum(forces::UniformGravity{m}, forces::LinearDrag{b});
            SimOptions opt;
            opt.t0 = 0.0;
            opt.t_end = 3.0;
            opt.dt = 1e-3;
            opt.method = Method::RK4;
            const Trajectory traj = simulate(p, force, opt);
            const Vec3 r = analytic::linear_drag_position(params, Vec3{}, Vec3{vx0, vy0, 0.0}, 3.0);
            const Vec3 v = analytic::linear_drag_velocity(params, Vec3{vx0, vy0, 0.0}, 3.0);
            NT_CLOSE(traj.back().r.x, r.x, 1e-10);
            NT_CLOSE(traj.back().r.y, r.y, 1e-10);
            NT_CLOSE(traj.back().v.x, v.x, 1e-10);
            NT_CLOSE(traj.back().v.y, v.y, 1e-10);
        }
    }

    // linear_drag_range vs RK4 + event-bisected ground impact (simulate_until
    // with events::ground_impact), several drag strengths.
    {
        const double g = constants::g_earth;
        const double m = 0.145;
        const double v0 = 30.0, theta = 45.0 * constants::deg;
        const double vx0 = v0 * std::cos(theta), vy0 = v0 * std::sin(theta);
        for (double b : {1e-9, 1e-3, 0.0145, 0.1, 0.5}) {
            Particle p{m, Vec3{}, Vec3{vx0, vy0, 0.0}};
            auto force = forces::sum(forces::UniformGravity{m}, forces::LinearDrag{b});
            SimOptions opt;
            opt.t0 = 0.0;
            opt.t_end = 20.0;
            opt.dt = 1e-3;
            opt.method = Method::RK4;
            const Trajectory traj = simulate_until(p, force, opt, events::ground_impact(0.0));
            const double R = analytic::linear_drag_range(analytic::LinearDragParams{m, b, g}, vx0, vy0);
            NT_CHECK(std::fabs(traj.back().r.x - R) <= 1e-9 * R);
            NT_CHECK(std::fabs(traj.back().r.y) < 1e-9);
        }
    }

    // Quadratic drag: horizontal coast x(t) = (m/c) ln(1 + c v0 t/m) and its
    // speed v0/(1 + c v0 t/m), RK4 with no gravity; and the c -> 0 limit.
    {
        const double m = 2.0, v0 = 10.0;
        for (double c : {0.0, 1e-9, 0.05, 0.3}) {
            Particle p{m, Vec3{}, Vec3{v0, 0.0, 0.0}};
            auto force = forces::QuadraticDrag{c};
            SimOptions opt;
            opt.t0 = 0.0;
            opt.t_end = 5.0;
            opt.dt = 1e-3;
            opt.method = Method::RK4;
            const Trajectory traj = simulate(p, force, opt);
            NT_CLOSE(traj.back().r.x, analytic::quadratic_drag_horizontal_distance(m, c, v0, 5.0), 1e-10);
            NT_CLOSE(traj.back().v.x, analytic::quadratic_drag_horizontal_speed(m, c, v0, 5.0), 1e-10);
        }
    }

    return newton_test::report("numeric_vs_analytic");
}
