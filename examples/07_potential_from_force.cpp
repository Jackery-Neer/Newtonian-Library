#include <cstdio>
#include <vector>

#include <newton/newton.hpp>

int main() {
    using namespace newton;
    const forces::Spring spring{8.0};  // N/m
    const Vec3 end{0.5, 0.0, 0.0};
    const auto potential = potentials::potential_from_force(spring);  // U(0) = 0
    std::printf("Spring energy at x = %.2f m [J]  negative work %.6f, kx^2/2 %.6f\n",
                end.x, potential(end), 0.5 * spring.k * norm2(end));

    // Compare two paths from the origin to the same endpoint.
    const auto restoring = [spring](const Vec3& r) { return spring(0.0, r, {}); };
    const auto swirl = [](const Vec3& r) { return Vec3{-r.y, r.x, 0.0}; };
    const std::vector<Vec3> detour{{}, {0.0, 1.0, 0.0}, end};
    const auto compare_paths = [&](const char* name, const auto& field) {
        const auto report = potentials::check_conservative(field);
        std::printf("%s  work [J] direct %.3f, detour %.3f, curl_z %.3f N/m (%s)\n", name,
                    fields::line_integral(field, {}, end), fields::line_integral(field, detour),
                    fields::curl(field, end).z, potentials::to_string(report.verdict));
    };
    compare_paths("Spring", restoring);
    compare_paths("Swirl ", swirl);

    // Curl vanishes off the z axis, but a loop around the singular axis encloses a hole.
    const auto vortex = [swirl](const Vec3& r) { return swirl(r) / (r.x * r.x + r.y * r.y); };
    const auto report = potentials::check_conservative(vortex);
    std::printf("Vortex  circulation %.6f J (expected 2 pi), %s\n",
                fields::circulation(vortex, {}, {0, 0, 1}, 0.5), potentials::to_string(report.verdict));
    potentials::CheckOptions side;
    side.region = {{1, -1, -1}, {3, 1, 1}};
    const auto local = potentials::find_potential(vortex, side, Vec3{2, 0, 0});
    if (!local.has_potential()) {
        std::fprintf(stderr, "%s\n", potentials::describe(local).c_str());
        return 1;
    }
    std::printf("With the axis outside the box, U(1,1,0) = %.6f J (expected -pi/4)\n",
                local.U(Vec3{1, 1, 0}));

    // Gravity has a potential. Drag depends on velocity, so integrate its power along the fall.
    const Particle drop{1.0, {0, 0.8, 0}, {}};
    const auto net = forces::sum(forces::UniformGravity{drop.mass}, forces::LinearDrag{0.5});
    const auto gravity = potentials::find_potential(potentials::velocity_independent_part(net));
    const auto drag = potentials::velocity_dependent_part(net);
    if (!gravity.has_potential()) {
        std::fprintf(stderr, "%s\n", potentials::describe(gravity).c_str());
        return 1;
    }
    const auto flight = simulate_until(drop, net, SimOptions{}, events::ground_impact());
    const double initial = analysis::total_energy(drop.mass, flight.front(), gravity.U);
    const double final = analysis::total_energy(drop.mass, flight.back(), gravity.U);
    std::printf("Fall with drag [J]  energy change %.6f, work by drag %.6f\n",
                final - initial, analysis::work_done(flight, drag).back());
}
