// Vertical launch from rest under uniform gravity, with no air resistance.
#include <cstdio>

#include <newton/analytic/rocket.hpp>
#include <newton/systems/rocket.hpp>

int main() {
    newton::systems::RocketParams rocket;
    rocket.m0 = 2.0;          // initial mass [kg]
    rocket.m_dry = 1.0;       // mass at burnout [kg]
    rocket.v_ex = 100.0;      // exhaust speed relative to the rocket [m/s]
    rocket.burn_rate = 0.25;  // mass expelled per second [kg/s]

    const auto flight = newton::systems::simulate_rocket(rocket);
    const auto& burnout = flight.back();
    const double exact_v = newton::analytic::rocket_velocity_gravity(
        rocket.v_ex, rocket.m0, rocket.burn_rate, rocket.g, burnout.t);

    std::printf("Burnout at %.2f s after %zu RK4 steps\n", burnout.t, flight.size() - 1);
    std::printf("Altitude                   %.6f m\n", burnout.y);
    std::printf("Velocity (RK4)             %.6f m/s\n", burnout.v);
    std::printf("Velocity (rocket equation) %.6f m/s\n", exact_v);
}
