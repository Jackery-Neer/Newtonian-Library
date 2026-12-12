// tests/test_integrators.cpp — properties every integrator and simulate() must have:
//   (a) constant force: Verlet and RK4 reproduce ½at² to ~1e-12; Euler and semi-implicit Euler don't;
//   (b) convergence order on SHM: p = 1 (Euler, semi-implicit), 2 (Verlet), 4 (RK4);
//   (c) SHM energy over 100 periods: Euler grows, semi-implicit and Verlet stay bounded, RK4 decays negligibly;
//   (d) simulate()'s last sample lands on t_end, with t = t0 + i*dt rather than accumulated;
//   (e) a non-integral interval ends with one short final step;
//   (f) invalid time options throw invalid_argument;
//   (g) an impact exactly on a later step endpoint is detected.
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "test_util.hpp"
#include <newton/newton.hpp>

using namespace newton;

namespace {

/// Runs simulate() on the pure SHM force F = -k r (Spring at the origin, natural_length 0,
/// k = m*omega0^2) and returns the max |x_numeric(t) - x_analytic(t)| over every recorded sample.
double shm_max_error(Method method, double dt, double omega0, double T_end) {
    Particle p{1.0, Vec3{1.0, 0.0, 0.0}, Vec3{}};  // x0=1, v0=0, m=1
    forces::Spring spring{omega0 * omega0, Vec3{}, 0.0};
    SimOptions opt;
    opt.t0 = 0.0;
    opt.t_end = T_end;
    opt.dt = dt;
    opt.method = method;
    Trajectory traj = simulate(p, spring, opt);

    analytic::SHM shm{omega0, 1.0, 0.0};
    double e = 0.0;
    for (const State& s : traj.states) {
        e = std::fmax(e, std::fabs(s.r.x - shm.x(s.t)));
    }
    return e;
}

/// Observed order p = log2(e(dt) / e(dt/2)) from the finest pair, dt0/8 and dt0/16. Coarse steps
/// are not yet asymptotic (Euler's estimate is 1.27 at the coarsest pair, 1.02 at the finest).
double observed_order(Method method, double omega0, double T_end, double dt0) {
    double e_prev = shm_max_error(method, dt0 / 8.0, omega0, T_end);
    double e_last = shm_max_error(method, dt0 / 16.0, omega0, T_end);
    return std::log2(e_prev / e_last);
}

}  // namespace

int main() {
    // (a) Constant force: the exact motion is r = r0 + v0 t + a t^2/2, v = v0 + a t. Verlet and RK4
    // reproduce it to roundoff at any dt; Euler and semi-implicit Euler lack the a dt^2/2 term and don't.
    {
        const double mass = 2.0;
        const Vec3 F{3.0, -5.0, 7.0};
        forces::ConstantForce force{F};
        const Vec3 a = F / mass;
        const Vec3 r0{0.0, 0.0, 0.0};
        const Vec3 v0{1.0, 2.0, 3.0};
        const double dt = 0.1;
        const int n = 10;  // T = 1.0 s

        State s_euler{r0, v0, 0.0};
        State s_semi{r0, v0, 0.0};
        State s_verlet{r0, v0, 0.0};
        State s_rk4{r0, v0, 0.0};
        for (int i = 0; i < n; ++i) {
            s_euler = integrators::euler_step(s_euler, mass, dt, force);
            s_semi = integrators::semi_implicit_euler_step(s_semi, mass, dt, force);
            s_verlet = integrators::velocity_verlet_step(s_verlet, mass, dt, force);
            s_rk4 = integrators::rk4_step(s_rk4, mass, dt, force);
        }

        const double T = n * dt;
        const Vec3 r_exact = r0 + v0 * T + 0.5 * T * T * a;
        const Vec3 v_exact = v0 + a * T;

        // Verlet and RK4: exact to roundoff (1e-12) at dt = 0.1.
        NT_CLOSE_VEC3(s_verlet.r, r_exact, 1e-12);
        NT_CLOSE_VEC3(s_verlet.v, v_exact, 1e-12);
        NT_CLOSE_VEC3(s_rk4.r, r_exact, 1e-12);
        NT_CLOSE_VEC3(s_rk4.v, v_exact, 1e-12);

        // Euler and semi-implicit Euler: position error is O(dt), well above roundoff here.
        NT_CHECK(norm(s_euler.r - r_exact) > 1e-4);
        NT_CHECK(norm(s_semi.r - r_exact) > 1e-4);
    }

    // (b) SHM convergence order over one period: observed order within +-0.2 of each method's order.
    {
        const double omega0 = 1.0;
        const double T = 2.0 * constants::pi / omega0;

        const double p_euler = observed_order(Method::Euler, omega0, T, T / 20.0);
        const double p_semi = observed_order(Method::SemiImplicitEuler, omega0, T, T / 20.0);
        const double p_verlet = observed_order(Method::VelocityVerlet, omega0, T, T / 10.0);
        const double p_rk4 = observed_order(Method::RK4, omega0, T, T / 4.0);

        NT_CLOSE(p_euler, 1.0, 0.2);
        NT_CLOSE(p_semi, 1.0, 0.2);
        NT_CLOSE(p_verlet, 2.0, 0.2);
        NT_CLOSE(p_rk4, 4.0, 0.2);
    }

    // (c) Energy over 100 periods with dt = T/1000. The symplectic methods' bounded wobble
    // (~k/2 and ~k^2/4, k = omega*dt) is well under 1%.
    {
        const double omega0 = 1.0;
        const double T = 2.0 * constants::pi / omega0;
        const double dt = T / 1000.0;
        const double T_end = 100.0 * T;
        const double k = omega0 * omega0;  // spring constant, m=1 -> k=omega0^2

        auto run = [&](Method method) {
            Particle p{1.0, Vec3{1.0, 0.0, 0.0}, Vec3{}};
            forces::Spring spring{k, Vec3{}, 0.0};
            SimOptions opt;
            opt.t0 = 0.0;
            opt.t_end = T_end;
            opt.dt = dt;
            opt.method = method;
            return simulate(p, spring, opt);
        };
        auto U = analysis::spring_U(k);

        const Trajectory traj_euler = run(Method::Euler);
        const Trajectory traj_semi = run(Method::SemiImplicitEuler);
        const Trajectory traj_verlet = run(Method::VelocityVerlet);
        const Trajectory traj_rk4 = run(Method::RK4);

        const std::vector<double> drift_euler = analysis::energy_drift(traj_euler, U);
        const std::vector<double> drift_semi = analysis::energy_drift(traj_semi, U);
        const std::vector<double> drift_verlet = analysis::energy_drift(traj_verlet, U);
        const std::vector<double> drift_rk4 = analysis::energy_drift(traj_rk4, U);

        auto max_abs = [](const std::vector<double>& d) {
            double m = 0.0;
            for (double x : d) m = std::fmax(m, std::fabs(x));
            return m;
        };

        // Euler diverges exponentially.
        NT_CHECK(std::fabs(drift_euler.back()) > 0.10);

        // Semi-implicit Euler and Verlet: bounded oscillation, within 1% throughout.
        NT_CHECK(max_abs(drift_semi) < 0.01);
        NT_CHECK(max_abs(drift_verlet) < 0.01);

        // RK4: a minuscule monotone decay, orders of magnitude below the 1% band.
        NT_CHECK(max_abs(drift_rk4) < 1e-6);
    }

    // (d) Time bookkeeping: t = t0 + n*dt, not accumulated. dt = 0.1 is inexact in binary, so
    // accumulation would drift.
    {
        Particle p{1.0, Vec3{}, Vec3{1.0, 0.0, 0.0}};
        forces::ConstantForce zero_force{};  // F = 0: trivial motion, only the time axis matters here
        SimOptions opt;
        opt.t0 = 0.0;
        opt.t_end = 3.7;
        opt.dt = 0.1;  // t_end/dt = 37 exactly in real arithmetic, inexact in binary

        for (Method m : {Method::Euler, Method::SemiImplicitEuler, Method::VelocityVerlet, Method::RK4}) {
            opt.method = m;
            const Trajectory traj = simulate(p, zero_force, opt);
            NT_CLOSE(traj.back().t, opt.t_end, 1e-12);
        }
    }

    // (e) A non-integral interval takes nominal dt steps, then one short final step ending exactly at t_end.
    {
        const auto zero_force = [](double, const Vec3&, const Vec3&) { return Vec3{}; };
        const Particle p{1.0, Vec3{}, Vec3{1.0, 0.0, 0.0}};
        SimOptions opt;
        opt.t0 = 0.25;
        opt.t_end = 1.0;
        opt.dt = 0.4;
        opt.method = Method::RK4;

        const Trajectory traj = simulate(p, zero_force, opt);
        NT_CHECK(traj.size() == 3);  // t = 0.25, 0.65, then a 0.35 s final step to 1.0
        NT_CLOSE(traj.states[1].t, 0.65, 1e-12);
        NT_CLOSE(traj.back().t, opt.t_end, 1e-12);
        NT_CLOSE(traj.back().r.x, opt.t_end - opt.t0, 1e-12);
    }

    // (f) Invalid time options throw invalid_argument with an explanatory message.
    {
        const auto zero_force = [](double, const Vec3&, const Vec3&) { return Vec3{}; };
        const auto clear_invalid_argument = [](auto&& run, const char* expected_text) {
            try {
                run();
            } catch (const std::invalid_argument& error) {
                return std::string(error.what()).find(expected_text) != std::string::npos;
            } catch (...) {
                return false;
            }
            return false;
        };

        SimOptions zero_dt;
        zero_dt.t_end = 1.0;
        zero_dt.dt = 0.0;
        NT_CHECK(clear_invalid_argument([&] { (void)simulate(Particle{}, zero_force, zero_dt); }, "dt"));

        SimOptions reverse_interval;
        reverse_interval.t0 = 2.0;
        reverse_interval.t_end = 1.0;
        reverse_interval.dt = 0.1;
        NT_CHECK(clear_invalid_argument(
            [&] { (void)simulate_until(Particle{}, zero_force, reverse_interval, events::ground_impact()); }, "t_end"));

        SimOptions nonfinite_start;
        nonfinite_start.t0 = std::numeric_limits<double>::quiet_NaN();
        nonfinite_start.t_end = 1.0;
        nonfinite_start.dt = 0.1;
        NT_CHECK(clear_invalid_argument([&] { (void)simulate(Particle{}, zero_force, nonfinite_start); }, "finite"));
    }

    // (g) An impact exactly on a later step endpoint is still an event; the initial y = 0 is not one.
    {
        const auto gravity = [](double, const Vec3&, const Vec3&) { return Vec3{0.0, -1.0, 0.0}; };
        const Particle p{1.0, Vec3{}, Vec3{0.0, 1.0, 0.0}};
        SimOptions opt;
        opt.t_end = 4.0;
        opt.dt = 1.0;
        opt.method = Method::RK4;

        const Trajectory impact = simulate_until(p, gravity, opt, events::ground_impact());
        NT_CHECK(impact.size() == 3);  // launch, apex at t = 1, exact return at t = 2
        NT_CLOSE(impact.states[1].t, 1.0, 1e-12);
        NT_CLOSE(impact.back().t, 2.0, 1e-12);
        NT_CLOSE(impact.back().r.y, 0.0, 1e-12);
    }

    return newton_test::report("integrators");
}
