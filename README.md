# Newtonian Library

**Newton is a header-only C++17 library for simulating and checking Newtonian mechanics problems.** I built it as an honors project for my Mechanics 1 class, following topics from John R. Taylor’s *Classical Mechanics*.

I wanted to learn how to design a C++ library, use my own headers in other projects and codespaces, and automate builds and tests with a Makefile and a Bash script. The physics gave me a way to practice object-oriented programming. A `Particle` holds the initial conditions, each force object represents a physical law, and a `Trajectory` records the motion. I can change the forces or the numerical method and compare the result with an equation I worked out in class.

## Copy Newton into your C++ project

Copy the entire [`include/newton/`](include/newton/) folder into your project’s `include/` directory. Keep the subfolders together so Newton’s headers can find each other. No separate build or linking step is required.

From the root of this repository, replace `../my-project` with the path to your C++ project and run

```sh
mkdir -p ../my-project/include
cp -R include/newton ../my-project/include/
```

You should now have `my-project/include/newton/newton.hpp`. Add this line to your `main.cpp` or use the [complete example below](#use-newton-in-another-project).

```cpp
#include <newton/newton.hpp>
```

From your project’s root, compile with the parent of `newton/` on the include path.

```sh
c++ -std=c++17 -Iinclude main.cpp -o flight
./flight
```

To share one copy across projects, run `make install PREFIX="$HOME/.local"` from this repository and compile with `-I"$HOME/.local/include"`. Use `make uninstall PREFIX="$HOME/.local"` to remove that copy.

## Build and run

The library uses only the C++ standard library. From the repository root, use a C++17 compiler and Make.

```sh
make
./build/01_free_fall
make check
```

The first example drops a particle from 100 m. Both the simulation and the equation `t = sqrt(2h/g)` give **4.51601 s** to reach the ground.

| Command | Result |
| --- | --- |
| `make` | Builds each [example](examples/) as a separate program in `build/`. |
| `make tests` | Compiles the [test suites](tests/) into `build/tests/`. |
| `make check` | Builds and runs the tests. A failed check produces a nonzero exit status. |
| `make debug` | Builds examples and tests in `build/debug/` with AddressSanitizer and UndefinedBehaviorSanitizer and runs the tests. |
| `./build.sh` | Uses Bash to compile all examples and tests and run the suites without Make. |
| `make clean` | Deletes `build/`, including generated CSV files. |

Set `CXX` to choose a compiler, for example `make CXX=clang++ check` or `CXX=g++ ./build.sh`.

## Use Newton in another project

Save this as `main.cpp` in your project and compile it with the [commands above](#copy-newton-into-your-c-project). It compares the range of a baseball in a vacuum with its range under quadratic air resistance.

```cpp
#include <cmath>
#include <cstdio>
#include <newton/newton.hpp>

int main() {
    using namespace newton;
    const double speed = 30.0;                  // m/s
    const double angle = 45.0 * constants::deg;
    const Particle ball{0.145, {}, {speed * std::cos(angle), speed * std::sin(angle), 0.0}};
    const forces::UniformGravity gravity{ball.mass};
    const forces::QuadraticDrag drag{forces::quadratic_drag_sphere_air(0.07)};  // 7 cm diameter

    SimOptions options;
    options.t_end = 10.0;
    const auto flight = simulate_until(ball, forces::sum(gravity, drag), options,
                                       events::ground_impact());
    std::printf("Vacuum %.2f m, with drag %.2f m\n",
                analytic::range(speed, angle), flight.back().r.x);
}
```

Expected output is `Vacuum 91.77 m, with drag 59.14 m`.

If your project sits alongside `newtonian-library/`, you can also use the repository’s headers directly with `-I../newtonian-library/include`. This picks up edits to Newton the next time you compile.

## How a simulation works

Newton uses SI units, radians and Cartesian vectors. Uniform gravity points along negative y by default. The main solver follows one particle with positive, constant mass. A force takes `(t, r, v)` and returns a `Vec3` in newtons. Combine force objects or your own functions with `forces::sum`.

- [`simulate`](include/newton/simulate.hpp) advances position and velocity to `t_end`. The defaults are RK4 and a 0.001 s step. `record_every` controls how many steps separate saved states. The initial and final states are always included.
- `simulate_until` also checks an event at each step. It refines a sign change by bisection and ignores an initial zero, so a launch from ground level can return to the ground. Choose a step small enough to resolve the crossing. If none is detected, the trajectory ends at `t_end`.
- [`analysis::energy_drift`](include/newton/analysis/energy.hpp) measures relative energy change. For a conservative system this reveals numerical error. When drag does work or the potential varies with time, `energy_balance` accounts for those physical changes.

### Variable-mass rocket

The [rocket solver](include/newton/systems/rocket.hpp) starts from rest and integrates vertical motion with RK4. The fuel supply sets the burn time, `(m0 - m_dry) / burn_rate`. The duration determines how much of the flight to observe.

| Call in `newton::systems` | Flight simulated |
| --- | --- |
| `simulate_rocket(rocket)` | The complete burn in 1,000 steps, with `dt = burn_time(rocket) / 1000`. |
| `simulate_rocket(rocket, dt)` | The complete burn with a chosen nominal step. |
| `simulate_rocket(rocket, dt, t_end)` | Stop mid-burn, at burnout, or continue under gravity with zero thrust and constant dry mass. |

The solver adjusts the step within each phase to sample burnout exactly when reached and to finish at the requested end time. Each sample records time, mass, vertical velocity and altitude.

## Examples and plots

Run each program from the repository root. Programs that export data write to `build/`.

| Source | What to look for | CSV output |
| --- | --- | --- |
| [01 Free fall](examples/01_free_fall.cpp) | Impact time, range and apex height compared with vacuum equations | — |
| [02 Projectile drag](examples/02_projectile_drag.cpp) | How drag changes the range and best launch angle | `projectile_drag.csv` |
| [04 Rocket](examples/04_rocket.cpp) | Burnout velocity compared with the rocket equation including gravity | — |
| [05 Oscillations](examples/05_oscillations.cpp) | Free motion, three damping regimes and the driven resonance peak | `damping_regimes.csv`, `resonance.csv` |
| [06 Integrator comparison](examples/06_integrator_comparison.cpp) | Energy error over 200 periods with Euler, semi-implicit Euler, velocity Verlet and RK4 | `energy_drift.csv` |
| [07 Potential from force](examples/07_potential_from_force.cpp) | When work depends on the path and how drag changes mechanical energy | — |
| [08 Force from potential](examples/08_force_from_potential.cpp) | Motion from a numerical gradient, a moving spring and a damped Morse well | `morse_damped.csv` |

For plots, use Python 3 and Matplotlib. Without Matplotlib the [plotting script](scripts/plot_csv.py) lists the available columns.

```sh
./build/02_projectile_drag
python3 scripts/plot_csv.py build/projectile_drag.csv x y
./build/05_oscillations
python3 scripts/plot_csv.py build/resonance.csv
```

In the projectile plot, series 0, 1 and 2 represent vacuum, linear drag and quadratic drag. In the resonance plot, the numerical and analytical amplitudes peak near 1.98 rad/s.

## Library map

All headers live under [include/newton/](include/newton/).

| Module | Contents |
| --- | --- |
| [core](include/newton/core/) and [coords](include/newton/coords/) | Vectors, constants, particles, states, trajectories and conversions between Cartesian, cylindrical and spherical coordinates |
| [forces](include/newton/forces/) and [integrators](include/newton/integrators/) | Gravity, springs, drag, external drives, force composition and four single-step methods |
| [analytic](include/newton/analytic/) and [systems](include/newton/systems/) | Reference solutions for projectiles, drag, oscillators and rockets, plus the variable-mass simulator |
| [fields](include/newton/fields/) | Gradient, Jacobian, curl, divergence, line integrals and circulation |
| [potentials](include/newton/potentials/) | Check path independence, integrate a force to obtain potential energy or compute force from the negative gradient |
| [analysis](include/newton/analysis/) and [io](include/newton/io/) | Energy, work, momentum, center of mass, oscillation measurements and CSV export |

For an unfamiliar force, `potentials::find_potential` samples a region and checks the reference point. Check `has_potential()` before using the result. A numerical test can miss behavior between samples, so the verdict only provides evidence within the chosen region and time window.


# AI Usage

I used Claude and Codex to help test ideas, write documentation and comments, help with writing code, debugging, and composing. The usage was directed at learning how to structure libraries (which honestly is not very different from what I already knew how to do), doing tests, writing scripts, Makefile, and getting the correct structures from problems. By using AI, I was able to implement everything that I wanted, while also being able to understand everything that is implemented. 

AI is just a very good search tool, so I would verify the techniques with knwon methods, my course teachings, and John R. Taylor's Classical Mechanics. 

Some things are untested, but still may work. 