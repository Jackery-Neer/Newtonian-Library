#pragma once
// newton/newton.hpp — umbrella header: includes the whole library, grouped by module.

// core — vocabulary types used everywhere
#include <newton/core/constants.hpp>
#include <newton/core/vec3.hpp>
#include <newton/core/particle.hpp>
#include <newton/core/trajectory.hpp>

// coords — cylindrical and spherical polar coordinates; simulate in Cartesian,
// convert at the edges
#include <newton/coords/cylindrical_polar.hpp>
#include <newton/coords/spherical_polar.hpp>
#include <newton/coords/cartesian.hpp>

// fields — numerical gradient, curl and divergence of scalar/vector fields,
// and adaptive line integrals and circulation
#include <newton/fields/derivatives.hpp>
#include <newton/fields/line_integral.hpp>

// potentials — "is this force conservative?", potential energy from a force
// (U = -∫F·dr), and force from a potential energy (F = -∇U)
#include <newton/potentials/conservative.hpp>
#include <newton/potentials/potential_from_force.hpp>
#include <newton/potentials/force_from_potential.hpp>

// forces — force-law functors, composable with newton::forces::sum(...)
#include <newton/forces/forces.hpp>

// integrators — one-step methods State -> State
#include <newton/integrators/euler.hpp>
#include <newton/integrators/semi_implicit_euler.hpp>
#include <newton/integrators/velocity_verlet.hpp>
#include <newton/integrators/rk4.hpp>

// simulation driver — the time-stepping loop, recording, stop events
#include <newton/simulate.hpp>

// analytic — textbook solutions for comparison with simulated motion
#include <newton/analytic/projectile.hpp>
#include <newton/analytic/drag.hpp>
#include <newton/analytic/oscillator.hpp>
#include <newton/analytic/rocket.hpp>

// analysis — conserved-quantity diagnostics and trajectory measurements
#include <newton/analysis/energy.hpp>
#include <newton/analysis/momentum.hpp>
#include <newton/analysis/oscillation.hpp>

// systems — self-contained special-purpose simulators
#include <newton/systems/rocket.hpp>

// io — trajectory export for plotting
#include <newton/io/csv.hpp>
