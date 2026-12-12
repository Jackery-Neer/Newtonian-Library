#pragma once
// newton/forces/compose.hpp — combine several forces into one.

#include <newton/core/vec3.hpp>

namespace newton::forces {

/// sum(f1, f2, ...) -> a force returning the net force by superposition:
/// F_net(t, r, v) = f1(t, r, v) + f2(t, r, v) + ...; sum() of nothing is the zero force.
/// E.g. `sum(UniformGravity{m}, QuadraticDrag{c})` is a projectile with drag.
template <class... Fs>
[[nodiscard]] auto sum(Fs... fs) {
    return [fs...](double t, const Vec3& r, const Vec3& v) -> Vec3 {
        return (Vec3{} + ... + fs(t, r, v));
    };
}

}  // namespace newton::forces
