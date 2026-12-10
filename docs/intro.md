# ASC-ODE

ASC-ODE is a C++20 library for solving ordinary differential equations of the
form `y' = f(y)`. It provides explicit and implicit time-stepping methods and
example models for a mass–spring oscillator and an RC circuit.

## Time-stepping methods

The original first-order time-stepping methods are:

- **Explicit Euler**, a first-order explicit method.
- **Improved Euler**, implemented as the explicit midpoint Runge–Kutta method
  and therefore second order.
- **Implicit Euler**, a first-order method whose nonlinear step is solved with
  Newton's method.
- **Crank–Nicolson**, implemented as the trapezoidal rule and second order.
  Its nonlinear step also uses Newton's method.

The [Euler and model experiments](exercises_euler.md) explain these formulas,
and compare their accuracy and stability.

## Numerical experiments

The [mass–spring experiments](exercises_euler.md#massspring-experiments)
compare different time steps and end times using position, phase portraits
and energy. The [convergence study](exercises_euler.md#euler-convergence)
measures the orders of all four methods.

The [RC circuit experiments](exercises_euler.md#rc-experiments) compare a
nonstiff and a stiff parameter set. The plots show the effect of the time
step and the resolution of the fast transient. The
[stability functions](exercises_euler.md#euler-stability) explain the
observed growth, damping and oscillations.

## Runge–Kutta, adaptive control and mechanics

Arbitrary explicit and implicit Runge–Kutta tableaux, including Gauss and
Radau methods, are described in the [section 19 report](runge_kutta_exercises_report.md).
The [section 20 report](adaptive_exercises_report.md) adds embedded
Bogacki–Shampine 3(2), independent method pairs and adaptive step-size control.
The [section 21 report](mechanical_exercises_report.md) covers Newmark,
generalized-alpha, Störmer–Verlet, exact mechanical Jacobians and
Lagrange-multiplier distance constraints, with C++ and Python examples.
